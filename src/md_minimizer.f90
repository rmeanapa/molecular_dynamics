module md_minimizer_module
    use md_kinds,         only: dp
    use md_system_module, only: md_system
    implicit none
    private

    integer, parameter :: method_steepest_descent   = 1
    integer, parameter :: method_conjugate_gradient = 2
    integer, parameter :: status_length             = 32

    public :: md_minimization_result, md_minimizer

    type :: md_minimization_result
        logical                      :: converged         = .false.
        integer                      :: iterations        = 0
        integer                      :: force_evaluations = 0
        real(dp)                     :: initial_energy    = 0.0_dp
        real(dp)                     :: final_energy      = 0.0_dp
        real(dp)                     :: maximum_force     = 0.0_dp
        real(dp)                     :: last_step         = 0.0_dp
        character(len=status_length) :: status            = 'not-run'
    end type md_minimization_result

    type :: md_minimizer
        private
        integer  :: method                = 0
        integer  :: maximum_iterations    = 0
        integer  :: maximum_line_searches = 0
        real(dp) :: force_tolerance       = 0.0_dp
        real(dp) :: initial_step          = 0.0_dp
        real(dp) :: backtrack_factor      = 0.0_dp
        real(dp) :: armijo_constant       = 0.0_dp
        logical  :: is_constructed        = .false.
    contains
        procedure :: new  => minimizer_new
        procedure :: run  => minimizer_run
        procedure :: kill => minimizer_kill
        final :: minimizer_finalize
    end type md_minimizer

contains

    subroutine minimizer_new(self, method, maximum_iterations, force_tolerance, initial_step, &
            maximum_line_searches)
        class(md_minimizer), intent(inout)        :: self
        character(len=*),    intent(in)           :: method
        integer,             intent(in)           :: maximum_iterations
        real(dp),            intent(in)           :: force_tolerance, initial_step
        integer,             optional, intent(in) :: maximum_line_searches
        character(len=len(method))         :: normalized_method

        call self%kill()
        normalized_method = lowercase(method)
        select case (trim(normalized_method))
        case ('steepest-descent', 'steepest_descent', 'sd')
            self%method = method_steepest_descent
        case ('conjugate-gradient', 'conjugate_gradient', 'cg')
            self%method = method_conjugate_gradient
        case default
            error stop 'minimizer method must be steepest-descent or conjugate-gradient'
        end select
        if (maximum_iterations < 1) error stop 'minimizer iteration limit must be positive'
        if (force_tolerance <= 0.0_dp) error stop 'minimizer force tolerance must be positive'
        if (initial_step <= 0.0_dp) error stop 'minimizer initial step must be positive'

        self%maximum_iterations = maximum_iterations
        self%maximum_line_searches = 50
        if (present(maximum_line_searches)) self%maximum_line_searches = maximum_line_searches
        if (self%maximum_line_searches < 1) then
            error stop 'minimizer line-search limit must be positive'
        end if
        self%force_tolerance = force_tolerance
        self%initial_step = initial_step
        self%backtrack_factor = 0.5_dp
        self%armijo_constant = 1.0e-4_dp
        self%is_constructed = .true.
    end subroutine minimizer_new

    subroutine minimizer_run(self, system, result)
        class(md_minimizer),          intent(in)    :: self
        type(md_system),              intent(inout) :: system
        type(md_minimization_result), intent(out)   :: result
        real(dp), allocatable                     :: positions(:,:), forces(:,:), old_forces(:,:), direction(:,:)
        real(dp)                                  :: energy, beta, denominator, accepted_step
        integer                                   :: iteration, evaluations, n
        logical                                   :: accepted

        if (.not. self%is_constructed) error stop 'minimizer is not constructed'
        if (system%constraint_count() > 0) then
            error stop 'energy minimization does not yet support constrained systems'
        end if
        n = system%size()
        if (n < 2) error stop 'minimizer system is not constructed'
        allocate(positions(3, n), forces(3, n), old_forces(3, n), direction(3, n))
        call system%configuration(positions, forces, energy)

        result = md_minimization_result()
        result%initial_energy = energy
        result%final_energy = energy
        result%maximum_force = maximum_atom_force(forces)
        if (result%maximum_force <= self%force_tolerance) then
            result%converged = .true.
            result%status = 'converged'
            return
        end if

        direction = forces
        result%status = 'maximum-iterations'
        do iteration = 1, self%maximum_iterations
            if (sum(forces * direction) <= 0.0_dp) direction = forces
            old_forces = forces
            call line_search(self, system, positions, forces, energy, direction, accepted, &
                accepted_step, evaluations)
            result%force_evaluations = result%force_evaluations + evaluations

            if (.not. accepted .and. self%method == method_conjugate_gradient) then
                direction = old_forces
                call line_search(self, system, positions, forces, energy, direction, accepted, &
                    accepted_step, evaluations)
                result%force_evaluations = result%force_evaluations + evaluations
            end if
            if (.not. accepted) then
                result%status = 'line-search-failed'
                exit
            end if

            result%iterations = iteration
            result%last_step = accepted_step
            result%final_energy = energy
            result%maximum_force = maximum_atom_force(forces)
            if (result%maximum_force <= self%force_tolerance) then
                result%converged = .true.
                result%status = 'converged'
                exit
            end if

            if (self%method == method_steepest_descent) then
                direction = forces
            else
                denominator = sum(old_forces**2)
                beta = max(0.0_dp, sum(forces * (forces - old_forces)) / denominator)
                if (mod(iteration, 3 * n) == 0) beta = 0.0_dp
                direction = forces + beta * direction
            end if
        end do
    end subroutine minimizer_run

    subroutine line_search(self, system, positions, forces, energy, direction, accepted, &
            accepted_step, evaluations)
        class(md_minimizer), intent(in)    :: self
        type(md_system),     intent(inout) :: system
        real(dp),            intent(inout) :: positions(:,:), forces(:,:), energy
        real(dp),            intent(in)    :: direction(:,:)
        logical,             intent(out)   :: accepted
        real(dp),            intent(out)   :: accepted_step
        integer,             intent(out)   :: evaluations
        real(dp)                        :: unit_direction(size(direction, 1), size(direction, 2))
        real(dp)                        :: trial_positions(size(positions, 1), size(positions, 2))
        real(dp)                        :: trial_forces(size(forces, 1), size(forces, 2))
        real(dp)                        :: direction_scale, directional_derivative, trial_energy, step
        integer                         :: search

        direction_scale = sqrt(maxval(sum(direction**2, dim=1)))
        accepted = .false.
        accepted_step = 0.0_dp
        evaluations = 0
        if (direction_scale <= tiny(1.0_dp)) return
        unit_direction = direction / direction_scale
        directional_derivative = -sum(forces * unit_direction)
        if (directional_derivative >= 0.0_dp) return

        step = self%initial_step
        do search = 1, self%maximum_line_searches
            trial_positions = positions + step * unit_direction
            call system%set_positions(trial_positions)
            evaluations = evaluations + 1
            call system%configuration(trial_positions, trial_forces, trial_energy)
            if (trial_energy <= energy + self%armijo_constant * step * directional_derivative) then
                positions = trial_positions
                forces = trial_forces
                energy = trial_energy
                accepted = .true.
                accepted_step = step
                return
            end if
            step = step * self%backtrack_factor
        end do

        call system%set_positions(positions)
        evaluations = evaluations + 1
    end subroutine line_search

    real(dp) function maximum_atom_force(forces)
        real(dp), intent(in) :: forces(:,:)
        maximum_atom_force = sqrt(maxval(sum(forces**2, dim=1)))
    end function maximum_atom_force

    subroutine minimizer_kill(self)
        class(md_minimizer), intent(inout) :: self
        self%method = 0
        self%maximum_iterations = 0
        self%maximum_line_searches = 0
        self%force_tolerance = 0.0_dp
        self%initial_step = 0.0_dp
        self%backtrack_factor = 0.0_dp
        self%armijo_constant = 0.0_dp
        self%is_constructed = .false.
    end subroutine minimizer_kill

    subroutine minimizer_finalize(self)
        type(md_minimizer), intent(inout) :: self
        call self%kill()
    end subroutine minimizer_finalize

    pure function lowercase(value) result(lowered)
        character(len=*), intent(in) :: value
        character(len=len(value))    :: lowered
        integer                      :: code, i

        lowered = value
        do i = 1, len(value)
            code = iachar(value(i:i))
            if (code >= iachar('A') .and. code <= iachar('Z')) lowered(i:i) = achar(code + 32)
        end do
    end function lowercase

end module md_minimizer_module
