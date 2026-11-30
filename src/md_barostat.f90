module md_barostat_module
    use md_kinds,         only: dp
    use md_random_module, only: md_random_stream
    use md_system_module, only: md_observables, md_system
    implicit none
    private

    public :: md_barostat_statistics, md_monte_carlo_barostat

    type :: md_barostat_statistics
        integer  :: attempted_moves     = 0
        integer  :: accepted_moves      = 0
        real(dp) :: acceptance_fraction = 0.0_dp
    end type md_barostat_statistics

    type :: md_monte_carlo_barostat
        private
        real(dp)               :: target_temperature        = 0.0_dp
        real(dp)               :: target_pressure           = 0.0_dp
        real(dp)               :: maximum_log_volume_change = 0.0_dp
        integer                :: move_interval             = 0
        integer                :: attempts                  = 0
        integer                :: acceptances               = 0
        type(md_random_stream) :: random
        logical                :: is_constructed = .false.
    contains
        procedure :: new        => monte_carlo_barostat_new
        procedure :: step       => monte_carlo_barostat_step
        procedure :: statistics => monte_carlo_barostat_statistics
        procedure :: kill       => monte_carlo_barostat_kill
        final :: monte_carlo_barostat_finalize
    end type md_monte_carlo_barostat

contains

    subroutine monte_carlo_barostat_new(self, temperature, pressure, &
            maximum_log_volume_change, interval, seed)
        class(md_monte_carlo_barostat), intent(inout) :: self
        real(dp),                       intent(in)    :: temperature, pressure
        real(dp),                       intent(in)    :: maximum_log_volume_change
        integer,                        intent(in)    :: interval, seed

        call self%kill()
        if (temperature <= 0.0_dp) error stop 'barostat temperature must be positive'
        if (maximum_log_volume_change <= 0.0_dp) then
            error stop 'barostat maximum log-volume change must be positive'
        end if
        if (interval < 1) error stop 'barostat move interval must be positive'
        self%target_temperature = temperature
        self%target_pressure = pressure
        self%maximum_log_volume_change = maximum_log_volume_change
        self%move_interval = interval
        call self%random%new(seed)
        self%is_constructed = .true.
    end subroutine monte_carlo_barostat_new

    subroutine monte_carlo_barostat_step(self, system, dynamics_step, attempted, accepted)
        class(md_monte_carlo_barostat), intent(inout) :: self
        type(md_system),                intent(inout) :: system
        integer,                        intent(in)    :: dynamics_step
        logical,                        intent(out)   :: attempted, accepted
        type(md_observables)                          :: old_values, new_values
        real(dp), allocatable                         :: old_positions(:,:), forces(:,:)
        real(dp)                                      :: old_vectors(3, 3), logarithmic_change, scale
        real(dp)                                      :: beta, pressure_internal, log_acceptance
        logical                                       :: applied
        integer                                       :: n

        if (.not. self%is_constructed) error stop 'barostat is not constructed'
        if (dynamics_step < 1) error stop 'barostat dynamics step must be positive'
        attempted = .false.
        accepted = .false.
        if (mod(dynamics_step, self%move_interval) /= 0) return
        if (system%constraint_count() > 0) then
            error stop 'isotropic Monte Carlo barostat does not yet support constraints'
        end if

        attempted = .true.
        self%attempts = self%attempts + 1
        n = system%size()
        allocate(old_positions(3, n), forces(3, n))
        call system%configuration(old_positions, forces, old_values%potential_energy)
        call system%box_vectors(old_vectors)
        old_values = system%observables()

        logarithmic_change = self%maximum_log_volume_change * &
            (2.0_dp * self%random%uniform() - 1.0_dp)
        scale = exp(logarithmic_change / 3.0_dp)
        call system%scale_box(scale, applied)
        if (.not. applied) return

        new_values = system%observables()
        beta = 1.0_dp / (system%boltzmann_constant() * self%target_temperature)
        pressure_internal = self%target_pressure / system%pressure_conversion()
        log_acceptance = -beta * (new_values%potential_energy - old_values%potential_energy + &
            pressure_internal * (new_values%volume - old_values%volume)) + &
            real(n, dp) * log(new_values%volume / old_values%volume)
        if (log(self%random%uniform()) < min(0.0_dp, log_acceptance)) then
            accepted = .true.
            self%acceptances = self%acceptances + 1
        else
            call system%set_box_state(old_positions, old_vectors)
        end if
    end subroutine monte_carlo_barostat_step

    function monte_carlo_barostat_statistics(self) result(values)
        class(md_monte_carlo_barostat), intent(in) :: self
        type(md_barostat_statistics)               :: values

        if (.not. self%is_constructed) error stop 'barostat is not constructed'
        values%attempted_moves = self%attempts
        values%accepted_moves = self%acceptances
        if (self%attempts > 0) then
            values%acceptance_fraction = real(self%acceptances, dp) / real(self%attempts, dp)
        end if
    end function monte_carlo_barostat_statistics

    subroutine monte_carlo_barostat_kill(self)
        class(md_monte_carlo_barostat), intent(inout) :: self

        call self%random%kill()
        self%target_temperature = 0.0_dp
        self%target_pressure = 0.0_dp
        self%maximum_log_volume_change = 0.0_dp
        self%move_interval = 0
        self%attempts = 0
        self%acceptances = 0
        self%is_constructed = .false.
    end subroutine monte_carlo_barostat_kill

    subroutine monte_carlo_barostat_finalize(self)
        type(md_monte_carlo_barostat), intent(inout) :: self
        call self%kill()
    end subroutine monte_carlo_barostat_finalize

end module md_barostat_module
