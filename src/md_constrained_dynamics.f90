module md_constrained_dynamics_module
    use md_kinds,                    only: dp
    use md_constraint_solver_module, only: md_constraint_result
    use md_system_module,            only: md_system
    implicit none
    private

    public :: md_constrained_integrator

    type :: md_constrained_integrator
        private
        real(dp) :: tolerance          = 0.0_dp
        integer  :: maximum_iterations = 0
        logical  :: is_constructed     = .false.
    contains
        procedure :: new     => constrained_integrator_new
        procedure :: project => constrained_integrator_project
        procedure :: step    => constrained_integrator_step
        procedure :: kill    => constrained_integrator_kill
    end type md_constrained_integrator

contains

    subroutine constrained_integrator_new(self, tolerance, maximum_iterations)
        class(md_constrained_integrator), intent(inout) :: self
        real(dp),                         intent(in)    :: tolerance
        integer,                          intent(in)    :: maximum_iterations

        call self%kill()
        if (tolerance <= 0.0_dp) error stop 'constraint tolerance must be positive'
        if (maximum_iterations < 1) error stop 'constraint iteration limit must be positive'
        self%tolerance = tolerance
        self%maximum_iterations = maximum_iterations
        self%is_constructed = .true.
    end subroutine constrained_integrator_new

    subroutine constrained_integrator_project(self, system)
        class(md_constrained_integrator), intent(in)    :: self
        type(md_system),                  intent(inout) :: system
        real(dp), allocatable                        :: positions(:,:), velocities(:,:), forces(:,:), masses(:), corrections(:,:)
        real(dp)                                     :: boltzmann_constant
        integer                                      :: n
        type(md_constraint_result)                   :: position_result, velocity_result

        if (.not. self%is_constructed) error stop 'constrained integrator is not constructed'
        n = system%size()
        allocate(positions(3, n), velocities(3, n), forces(3, n), masses(n), corrections(3, n))
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        call system%apply_position_constraints(positions, self%tolerance, &
            self%maximum_iterations, corrections, position_result)
        if (.not. position_result%converged) error stop 'initial SHAKE/SETTLE projection did not converge'
        call system%set_state(positions, velocities)
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        call system%apply_velocity_constraints(positions, velocities, self%tolerance, &
            self%maximum_iterations, velocity_result)
        if (.not. velocity_result%converged) error stop 'initial RATTLE projection did not converge'
        call system%set_velocities(velocities)
    end subroutine constrained_integrator_project

    subroutine constrained_integrator_step(self, system, dt)
        class(md_constrained_integrator), intent(in)    :: self
        type(md_system),                  intent(inout) :: system
        real(dp),                         intent(in)    :: dt
        real(dp), allocatable                        :: positions(:,:), velocities(:,:), forces(:,:), masses(:), corrections(:,:)
        real(dp)                                     :: boltzmann_constant
        integer                                      :: atom, n
        type(md_constraint_result)                   :: position_result, velocity_result

        if (.not. self%is_constructed) error stop 'constrained integrator is not constructed'
        if (dt <= 0.0_dp) error stop 'constrained timestep must be positive'
        n = system%size()
        allocate(positions(3, n), velocities(3, n), forces(3, n), masses(n), corrections(3, n))
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)

        do atom = 1, n
            velocities(:, atom) = velocities(:, atom) + 0.5_dp * dt * forces(:, atom) / masses(atom)
        end do
        positions = positions + dt * velocities
        call system%apply_position_constraints(positions, self%tolerance, &
            self%maximum_iterations, corrections, position_result)
        if (.not. position_result%converged) error stop 'SHAKE/SETTLE position projection did not converge'
        velocities = velocities + corrections / dt

        call system%set_state(positions, velocities)
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        do atom = 1, n
            velocities(:, atom) = velocities(:, atom) + 0.5_dp * dt * forces(:, atom) / masses(atom)
        end do
        call system%apply_velocity_constraints(positions, velocities, self%tolerance, &
            self%maximum_iterations, velocity_result)
        if (.not. velocity_result%converged) error stop 'RATTLE velocity projection did not converge'
        call system%set_velocities(velocities)
    end subroutine constrained_integrator_step

    subroutine constrained_integrator_kill(self)
        class(md_constrained_integrator), intent(inout) :: self
        self%tolerance = 0.0_dp
        self%maximum_iterations = 0
        self%is_constructed = .false.
    end subroutine constrained_integrator_kill

end module md_constrained_dynamics_module
