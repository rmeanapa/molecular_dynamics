module md_thermal_module
    use md_kinds,                    only: dp
    use md_random_module,            only: md_random_stream
    use md_constraint_solver_module, only: md_constraint_result
    use md_system_module,            only: md_system
    implicit none
    private

    public :: md_langevin_integrator, md_velocity_generator

    type :: md_velocity_generator
        private
        real(dp)               :: target_temperature    = 0.0_dp
        logical                :: remove_center_of_mass = .true.
        logical                :: exact_temperature     = .false.
        type(md_random_stream) :: random
        logical                :: is_constructed = .false.
    contains
        procedure :: new   => velocity_generator_new
        procedure :: apply => velocity_generator_apply
        procedure :: kill  => velocity_generator_kill
    end type md_velocity_generator

    type :: md_langevin_integrator
        private
        real(dp)               :: target_temperature = 0.0_dp
        real(dp)               :: friction           = 0.0_dp
        type(md_random_stream) :: random
        logical                :: is_constructed = .false.
    contains
        procedure :: new  => langevin_new
        procedure :: step => langevin_step
        procedure :: kill => langevin_kill
    end type md_langevin_integrator

contains

    subroutine velocity_generator_new(self, temperature, seed, remove_center_of_mass, &
            exact_temperature)
        class(md_velocity_generator), intent(inout)        :: self
        real(dp),                     intent(in)           :: temperature
        integer,                      intent(in)           :: seed
        logical,                      optional, intent(in) :: remove_center_of_mass, exact_temperature

        call self%kill()
        if (temperature < 0.0_dp) error stop 'velocity-generation temperature must be non-negative'
        self%target_temperature = temperature
        self%remove_center_of_mass = .true.
        self%exact_temperature = .false.
        if (present(remove_center_of_mass)) self%remove_center_of_mass = remove_center_of_mass
        if (present(exact_temperature)) self%exact_temperature = exact_temperature
        call self%random%new(seed)
        self%is_constructed = .true.
    end subroutine velocity_generator_new

    subroutine velocity_generator_apply(self, system)
        class(md_velocity_generator), intent(inout) :: self
        type(md_system),              intent(inout) :: system
        real(dp), allocatable                       :: positions(:,:), velocities(:,:), forces(:,:), masses(:)
        real(dp), allocatable                       :: corrections(:,:)
        real(dp)                                    :: boltzmann_constant, momentum(3), total_mass, kinetic_energy, scale
        integer                                     :: atom, component, degrees_of_freedom, n
        type(md_constraint_result)                  :: constraint_result

        if (.not. self%is_constructed) error stop 'velocity generator is not constructed'
        n = system%size()
        allocate(positions(3, n), velocities(3, n), forces(3, n), masses(n))
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)

        do atom = 1, n
            scale = sqrt(boltzmann_constant * self%target_temperature / masses(atom))
            do component = 1, 3
                velocities(component, atom) = scale * self%random%normal()
            end do
        end do

        degrees_of_freedom = system%thermal_degrees_of_freedom() + 3
        if (self%remove_center_of_mass) then
            momentum = 0.0_dp
            total_mass = sum(masses)
            do atom = 1, n
                momentum = momentum + masses(atom) * velocities(:, atom)
            end do
            do atom = 1, n
                velocities(:, atom) = velocities(:, atom) - momentum / total_mass
            end do
            degrees_of_freedom = degrees_of_freedom - 3
        end if

        if (system%constraint_count() > 0) then
            allocate(corrections(3, n))
            call system%apply_position_constraints(positions, 1.0e-10_dp, 100, &
                corrections, constraint_result)
            if (.not. constraint_result%converged) then
                error stop 'velocity-generation position constraints did not converge'
            end if
            call system%set_state(positions, velocities)
            call system%apply_velocity_constraints(positions, velocities, 1.0e-10_dp, &
                100, constraint_result)
            if (.not. constraint_result%converged) then
                error stop 'velocity-generation velocity constraints did not converge'
            end if
        end if

        if (self%exact_temperature .and. self%target_temperature > 0.0_dp) then
            kinetic_energy = 0.0_dp
            do atom = 1, n
                kinetic_energy = kinetic_energy + 0.5_dp * masses(atom) * sum(velocities(:, atom)**2)
            end do
            if (kinetic_energy <= tiny(1.0_dp)) error stop 'generated velocities have zero kinetic energy'
            scale = sqrt(real(degrees_of_freedom, dp) * boltzmann_constant * &
                self%target_temperature / (2.0_dp * kinetic_energy))
            velocities = scale * velocities
        end if

        call system%set_velocities(velocities)
    end subroutine velocity_generator_apply

    subroutine velocity_generator_kill(self)
        class(md_velocity_generator), intent(inout) :: self
        call self%random%kill()
        self%target_temperature = 0.0_dp
        self%remove_center_of_mass = .true.
        self%exact_temperature = .false.
        self%is_constructed = .false.
    end subroutine velocity_generator_kill

    subroutine langevin_new(self, temperature, friction, seed)
        class(md_langevin_integrator), intent(inout) :: self
        real(dp),                      intent(in)    :: temperature, friction
        integer,                       intent(in)    :: seed

        call self%kill()
        if (temperature < 0.0_dp) error stop 'Langevin temperature must be non-negative'
        if (friction <= 0.0_dp) error stop 'Langevin friction must be positive'
        self%target_temperature = temperature
        self%friction = friction
        call self%random%new(seed)
        self%is_constructed = .true.
    end subroutine langevin_new

    subroutine langevin_step(self, system, dt)
        class(md_langevin_integrator), intent(inout) :: self
        type(md_system),               intent(inout) :: system
        real(dp),                      intent(in)    :: dt
        real(dp), allocatable                        :: positions(:,:), velocities(:,:), forces(:,:), masses(:)
        real(dp)                                     :: boltzmann_constant, decay, random_scale
        integer                                      :: atom, component, n

        if (.not. self%is_constructed) error stop 'Langevin integrator is not constructed'
        if (dt <= 0.0_dp) error stop 'Langevin timestep must be positive'
        if (system%constraint_count() > 0) then
            error stop 'BAOAB Langevin does not yet support constrained systems'
        end if
        n = system%size()
        allocate(positions(3, n), velocities(3, n), forces(3, n), masses(n))
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)

        do atom = 1, n
            velocities(:, atom) = velocities(:, atom) + 0.5_dp * dt * forces(:, atom) / masses(atom)
        end do
        positions = positions + 0.5_dp * dt * velocities

        decay = exp(-self%friction * dt)
        do atom = 1, n
            random_scale = sqrt((1.0_dp - decay**2) * boltzmann_constant * &
                self%target_temperature / masses(atom))
            do component = 1, 3
                velocities(component, atom) = decay * velocities(component, atom) + &
                    random_scale * self%random%normal()
            end do
        end do

        positions = positions + 0.5_dp * dt * velocities
        call system%set_state(positions, velocities)
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        do atom = 1, n
            velocities(:, atom) = velocities(:, atom) + 0.5_dp * dt * forces(:, atom) / masses(atom)
        end do
        call system%set_velocities(velocities)
    end subroutine langevin_step

    subroutine langevin_kill(self)
        class(md_langevin_integrator), intent(inout) :: self
        call self%random%kill()
        self%target_temperature = 0.0_dp
        self%friction = 0.0_dp
        self%is_constructed = .false.
    end subroutine langevin_kill

end module md_thermal_module
