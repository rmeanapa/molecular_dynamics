module md_driver_module
    use md_kinds,                       only: dp
    use md_barostat_module,             only: md_barostat_statistics, md_monte_carlo_barostat
    use md_force_field_module,          only: force_field
    use md_constrained_dynamics_module, only: md_constrained_integrator
    use md_minimizer_module,            only: md_minimization_result, md_minimizer
    use md_system_module,               only: md_observables, md_system
    use md_thermal_module,              only: md_langevin_integrator, md_velocity_generator
    use md_io_module,                   only: md_trajectory_writer, read_checkpoint, &
        io_write_checkpoint => write_checkpoint
    use md_structure_io_module,         only: read_coordinates, read_topology
    use md_topology_module,             only: md_topology
    implicit none
    private

    public :: md_barostat_statistics, md_driver, md_minimization_result

    type :: md_driver
        private
        type(md_system), allocatable :: system
        real(dp)                     :: dt             = 0.0_dp
        integer                      :: nsteps         = 0
        integer                      :: sample_every   = 0
        integer                      :: current_step   = 0
        real(dp)                     :: current_time   = 0.0_dp
        logical                      :: is_constructed = .false.
    contains
        procedure :: new                 => md_driver_new
        procedure :: new_triclinic       => md_driver_new_triclinic
        procedure :: new_from_files      => md_driver_new_from_files
        procedure :: new_from_checkpoint => md_driver_new_from_checkpoint
        procedure :: run                 => md_driver_run
        procedure :: minimize            => md_driver_minimize
        procedure :: generate_velocities => md_driver_generate_velocities
        procedure :: run_langevin        => md_driver_run_langevin
        procedure :: run_npt             => md_driver_run_npt
        procedure :: run_constrained     => md_driver_run_constrained
        procedure :: particle            => md_driver_particle
        procedure :: observables         => md_driver_observables
        procedure :: write_checkpoint    => md_driver_write_checkpoint
        procedure :: progress            => md_driver_progress
        procedure :: enable_pme          => md_driver_enable_pme
        procedure :: disable_pme         => md_driver_disable_pme
        procedure :: pme_parameters      => md_driver_pme_parameters
        procedure :: neighbor_statistics => md_driver_neighbor_statistics
        procedure :: kill                => md_driver_kill
        final :: md_driver_finalize
    end type md_driver

contains

    subroutine md_driver_new(self, positions, velocities, box_length, topology, force_field_file, &
            dt, nsteps, sample_every, neighbor_skin)
        class(md_driver),  intent(inout)        :: self
        real(dp),          intent(in)           :: positions(:,:), velocities(:,:)
        real(dp),          intent(in)           :: box_length, dt
        type(md_topology), intent(in)           :: topology
        character(len=*),  intent(in)           :: force_field_file
        integer,           intent(in)           :: nsteps, sample_every
        real(dp),          optional, intent(in) :: neighbor_skin
        type(force_field)               :: field

        call self%kill()
        if (dt <= 0.0_dp) error stop 'driver timestep must be positive'
        if (nsteps < 1) error stop 'driver step count must be positive'
        if (sample_every < 1) error stop 'driver sampling interval must be positive'
        if (.not. topology%loaded()) error stop 'driver topology is not constructed'

        call field%read(force_field_file)
        allocate(self%system)
        if (present(neighbor_skin)) then
            call self%system%new(positions, velocities, box_length, topology, field, neighbor_skin)
        else
            call self%system%new(positions, velocities, box_length, topology, field)
        end if
        call field%kill()
        self%dt = dt
        self%nsteps = nsteps
        self%sample_every = sample_every
        self%is_constructed = .true.
    end subroutine md_driver_new

    subroutine md_driver_new_triclinic(self, positions, velocities, box_vectors, topology, &
            force_field_file, dt, nsteps, sample_every, neighbor_skin)
        class(md_driver),  intent(inout)        :: self
        real(dp),          intent(in)           :: positions(:,:), velocities(:,:), box_vectors(3, 3)
        real(dp),          intent(in)           :: dt
        type(md_topology), intent(in)           :: topology
        character(len=*),  intent(in)           :: force_field_file
        integer,           intent(in)           :: nsteps, sample_every
        real(dp),          optional, intent(in) :: neighbor_skin
        type(force_field)               :: field

        call self%kill()
        if (dt <= 0.0_dp) error stop 'driver timestep must be positive'
        if (nsteps < 1) error stop 'driver step count must be positive'
        if (sample_every < 1) error stop 'driver sampling interval must be positive'
        if (.not. topology%loaded()) error stop 'driver topology is not constructed'

        call field%read(force_field_file)
        allocate(self%system)
        if (present(neighbor_skin)) then
            call self%system%new_triclinic(positions, velocities, box_vectors, topology, &
                field, neighbor_skin)
        else
            call self%system%new_triclinic(positions, velocities, box_vectors, topology, field)
        end if
        call field%kill()
        self%dt = dt
        self%nsteps = nsteps
        self%sample_every = sample_every
        self%is_constructed = .true.
    end subroutine md_driver_new_triclinic

    subroutine md_driver_new_from_files(self, coordinate_file, topology_file, force_field_file, &
            dt, nsteps, sample_every, neighbor_skin)
        class(md_driver), intent(inout)        :: self
        character(len=*), intent(in)           :: coordinate_file, topology_file, force_field_file
        real(dp),         intent(in)           :: dt
        integer,          intent(in)           :: nsteps, sample_every
        real(dp),         optional, intent(in) :: neighbor_skin
        real(dp), allocatable           :: positions(:,:), velocities(:,:)
        real(dp)                        :: box_vectors(3, 3)
        type(md_topology)               :: topology

        call read_coordinates(coordinate_file, positions, velocities, box_vectors)
        call read_topology(topology_file, topology)
        if (size(positions, 2) /= topology%atom_count()) then
            error stop 'coordinate atom count does not match topology'
        end if
        if (present(neighbor_skin)) then
            call self%new_triclinic(positions, velocities, box_vectors, topology, &
                force_field_file, dt, nsteps, sample_every, neighbor_skin)
        else
            call self%new_triclinic(positions, velocities, box_vectors, topology, &
                force_field_file, dt, nsteps, sample_every)
        end if
        call topology%kill()
    end subroutine md_driver_new_from_files

    subroutine md_driver_new_from_checkpoint(self, checkpoint_file, topology, &
            force_field_file, nsteps, sample_every, neighbor_skin)
        class(md_driver),  intent(inout)        :: self
        character(len=*),  intent(in)           :: checkpoint_file, force_field_file
        type(md_topology), intent(in)           :: topology
        integer,           intent(in)           :: nsteps, sample_every
        real(dp),          optional, intent(in) :: neighbor_skin
        real(dp), allocatable           :: positions(:,:), velocities(:,:)
        real(dp)                        :: box_vectors(3, 3), checkpoint_time, checkpoint_dt
        integer                         :: checkpoint_step
        type(force_field)               :: field

        call self%kill()
        if (nsteps < 1) error stop 'driver step count must be positive'
        if (sample_every < 1) error stop 'driver sampling interval must be positive'
        if (.not. topology%loaded()) error stop 'driver topology is not constructed'
        call read_checkpoint(checkpoint_file, positions, velocities, box_vectors, &
            checkpoint_step, checkpoint_time, checkpoint_dt)
        if (size(positions, 2) /= topology%atom_count()) then
            error stop 'checkpoint atom count does not match topology'
        end if
        call field%read(force_field_file)
        allocate(self%system)
        if (present(neighbor_skin)) then
            call self%system%new_triclinic(positions, velocities, box_vectors, topology, &
                field, neighbor_skin)
        else
            call self%system%new_triclinic(positions, velocities, box_vectors, topology, field)
        end if
        call field%kill()
        self%dt = checkpoint_dt
        self%nsteps = nsteps
        self%sample_every = sample_every
        self%current_step = checkpoint_step
        self%current_time = checkpoint_time
        self%is_constructed = .true.
    end subroutine md_driver_new_from_checkpoint

    subroutine md_driver_run(self, initial_values, final_values, output_unit, trajectory_file)
        class(md_driver),     intent(inout)        :: self
        type(md_observables), intent(out)          :: initial_values, final_values
        integer,              optional, intent(in) :: output_unit
        character(len=*),     optional, intent(in) :: trajectory_file
        type(md_observables)                   :: values
        type(md_trajectory_writer)             :: trajectory
        integer                                :: step

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        if (self%system%constraint_count() > 0) then
            error stop 'velocity-Verlet run has constraints; use run_constrained'
        end if

        initial_values = self%system%observables()
        if (present(trajectory_file)) then
            call trajectory%open(trajectory_file)
            call trajectory%write_frame(self%system, self%current_step, self%current_time, &
                initial_values)
        end if
        if (present(output_unit)) then
            call write_header(output_unit)
            call write_sample(output_unit, self%current_step, initial_values)
        end if

        do step = 1, self%nsteps
            call self%system%step(self%dt)
            self%current_step = self%current_step + 1
            self%current_time = self%current_time + self%dt
            if (mod(step, self%sample_every) == 0 .or. step == self%nsteps) then
                values = self%system%observables()
                if (present(output_unit)) then
                    call write_sample(output_unit, self%current_step, values)
                end if
                if (present(trajectory_file)) then
                    call trajectory%write_frame(self%system, self%current_step, &
                        self%current_time, values)
                end if
            end if
        end do

        final_values = self%system%observables()
        if (present(trajectory_file)) call trajectory%close()
    end subroutine md_driver_run

    subroutine md_driver_minimize(self, method, maximum_iterations, force_tolerance, &
            initial_step, result)
        class(md_driver),             intent(inout) :: self
        character(len=*),             intent(in)    :: method
        integer,                      intent(in)    :: maximum_iterations
        real(dp),                     intent(in)    :: force_tolerance, initial_step
        type(md_minimization_result), intent(out)   :: result
        type(md_minimizer)                        :: minimizer

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        call minimizer%new(method, maximum_iterations, force_tolerance, initial_step)
        call minimizer%run(self%system, result)
        call minimizer%kill()
    end subroutine md_driver_minimize

    subroutine md_driver_generate_velocities(self, temperature, seed, exact_temperature)
        class(md_driver), intent(inout)        :: self
        real(dp),         intent(in)           :: temperature
        integer,          intent(in)           :: seed
        logical,          optional, intent(in) :: exact_temperature
        type(md_velocity_generator)     :: generator
        logical                         :: exact

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        exact = .false.
        if (present(exact_temperature)) exact = exact_temperature
        call generator%new(temperature, seed, remove_center_of_mass=.true., &
            exact_temperature=exact)
        call generator%apply(self%system)
        call generator%kill()
    end subroutine md_driver_generate_velocities

    subroutine md_driver_run_langevin(self, temperature, friction, seed, initial_values, &
            final_values, output_unit, trajectory_file)
        class(md_driver),     intent(inout)        :: self
        real(dp),             intent(in)           :: temperature, friction
        integer,              intent(in)           :: seed
        type(md_observables), intent(out)          :: initial_values, final_values
        integer,              optional, intent(in) :: output_unit
        character(len=*),     optional, intent(in) :: trajectory_file
        type(md_langevin_integrator)           :: integrator
        type(md_observables)                   :: values
        type(md_trajectory_writer)             :: trajectory
        integer                                :: step

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        if (self%system%constraint_count() > 0) then
            error stop 'Langevin runs do not yet support constrained systems'
        end if
        call integrator%new(temperature, friction, seed)
        initial_values = self%system%observables()
        if (present(trajectory_file)) then
            call trajectory%open(trajectory_file)
            call trajectory%write_frame(self%system, self%current_step, self%current_time, &
                initial_values)
        end if
        if (present(output_unit)) then
            call write_header(output_unit)
            call write_sample(output_unit, self%current_step, initial_values)
        end if
        do step = 1, self%nsteps
            call integrator%step(self%system, self%dt)
            self%current_step = self%current_step + 1
            self%current_time = self%current_time + self%dt
            if (mod(step, self%sample_every) == 0 .or. step == self%nsteps) then
                values = self%system%observables()
                if (present(output_unit)) then
                    call write_sample(output_unit, self%current_step, values)
                end if
                if (present(trajectory_file)) then
                    call trajectory%write_frame(self%system, self%current_step, &
                        self%current_time, values)
                end if
            end if
        end do
        final_values = self%system%observables()
        if (present(trajectory_file)) call trajectory%close()
        call integrator%kill()
    end subroutine md_driver_run_langevin

    subroutine md_driver_run_npt(self, temperature, friction, target_pressure, &
            barostat_interval, maximum_log_volume_change, langevin_seed, barostat_seed, &
            initial_values, final_values, statistics, output_unit, trajectory_file)
        class(md_driver),             intent(inout)        :: self
        real(dp),                     intent(in)           :: temperature, friction, target_pressure
        integer,                      intent(in)           :: barostat_interval, langevin_seed, barostat_seed
        real(dp),                     intent(in)           :: maximum_log_volume_change
        type(md_observables),         intent(out)          :: initial_values, final_values
        type(md_barostat_statistics), intent(out)          :: statistics
        integer,                      optional, intent(in) :: output_unit
        character(len=*),             optional, intent(in) :: trajectory_file
        type(md_langevin_integrator)              :: integrator
        type(md_monte_carlo_barostat)             :: barostat
        type(md_trajectory_writer)                :: trajectory
        type(md_observables)                      :: values
        logical                                   :: attempted, accepted
        integer                                   :: step

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        if (self%system%constraint_count() > 0) then
            error stop 'NPT runs do not yet support constrained systems'
        end if
        call integrator%new(temperature, friction, langevin_seed)
        call barostat%new(temperature, target_pressure, maximum_log_volume_change, &
            barostat_interval, barostat_seed)
        initial_values = self%system%observables()
        if (present(trajectory_file)) then
            call trajectory%open(trajectory_file)
            call trajectory%write_frame(self%system, self%current_step, self%current_time, &
                initial_values)
        end if
        if (present(output_unit)) then
            call write_header(output_unit)
            call write_sample(output_unit, self%current_step, initial_values)
        end if

        do step = 1, self%nsteps
            call integrator%step(self%system, self%dt)
            self%current_step = self%current_step + 1
            self%current_time = self%current_time + self%dt
            call barostat%step(self%system, self%current_step, attempted, accepted)
            if (mod(step, self%sample_every) == 0 .or. step == self%nsteps) then
                values = self%system%observables()
                if (present(output_unit)) call write_sample(output_unit, self%current_step, values)
                if (present(trajectory_file)) then
                    call trajectory%write_frame(self%system, self%current_step, &
                        self%current_time, values)
                end if
            end if
        end do

        final_values = self%system%observables()
        statistics = barostat%statistics()
        if (present(trajectory_file)) call trajectory%close()
        call barostat%kill()
        call integrator%kill()
    end subroutine md_driver_run_npt

    subroutine md_driver_run_constrained(self, tolerance, maximum_iterations, initial_values, &
            final_values, output_unit, trajectory_file)
        class(md_driver),     intent(inout)        :: self
        real(dp),             intent(in)           :: tolerance
        integer,              intent(in)           :: maximum_iterations
        type(md_observables), intent(out)          :: initial_values, final_values
        integer,              optional, intent(in) :: output_unit
        character(len=*),     optional, intent(in) :: trajectory_file
        type(md_constrained_integrator)        :: integrator
        type(md_observables)                   :: values
        type(md_trajectory_writer)             :: trajectory
        integer                                :: step

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        if (self%system%constraint_count() < 1) error stop 'constrained run needs topology constraints'
        call integrator%new(tolerance, maximum_iterations)
        call integrator%project(self%system)
        initial_values = self%system%observables()
        if (present(trajectory_file)) then
            call trajectory%open(trajectory_file)
            call trajectory%write_frame(self%system, self%current_step, self%current_time, &
                initial_values)
        end if
        if (present(output_unit)) then
            call write_header(output_unit)
            call write_sample(output_unit, self%current_step, initial_values)
        end if
        do step = 1, self%nsteps
            call integrator%step(self%system, self%dt)
            self%current_step = self%current_step + 1
            self%current_time = self%current_time + self%dt
            if (mod(step, self%sample_every) == 0 .or. step == self%nsteps) then
                values = self%system%observables()
                if (present(output_unit)) then
                    call write_sample(output_unit, self%current_step, values)
                end if
                if (present(trajectory_file)) then
                    call trajectory%write_frame(self%system, self%current_step, &
                        self%current_time, values)
                end if
            end if
        end do
        final_values = self%system%observables()
        if (present(trajectory_file)) call trajectory%close()
        call integrator%kill()
    end subroutine md_driver_run_constrained

    subroutine md_driver_particle(self, i, position, velocity, force)
        class(md_driver), intent(in)  :: self
        integer,          intent(in)  :: i
        real(dp),         intent(out) :: position(3), velocity(3), force(3)

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        call self%system%particle(i, position, velocity, force)
    end subroutine md_driver_particle

    function md_driver_observables(self) result(values)
        class(md_driver), intent(in) :: self
        type(md_observables)         :: values

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        values = self%system%observables()
    end function md_driver_observables

    subroutine md_driver_write_checkpoint(self, filename)
        class(md_driver), intent(in) :: self
        character(len=*), intent(in) :: filename

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        call io_write_checkpoint(filename, self%system, self%current_step, &
            self%current_time, self%dt)
    end subroutine md_driver_write_checkpoint

    subroutine md_driver_progress(self, step, time)
        class(md_driver), intent(in)  :: self
        integer,          intent(out) :: step
        real(dp),         intent(out) :: time

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        step = self%current_step
        time = self%current_time
    end subroutine md_driver_progress

    subroutine md_driver_enable_pme(self, alpha, grid, backend)
        class(md_driver),                  intent(inout) :: self
        real(dp),                          intent(in)    :: alpha
        integer,                           intent(in)    :: grid(3)
        character(len=*), optional,        intent(in)    :: backend

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        if (present(backend)) then
            call self%system%enable_pme(alpha, grid, backend)
        else
            call self%system%enable_pme(alpha, grid)
        end if
    end subroutine md_driver_enable_pme

    subroutine md_driver_disable_pme(self)
        class(md_driver), intent(inout) :: self

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        call self%system%disable_pme()
    end subroutine md_driver_disable_pme

    subroutine md_driver_pme_parameters(self, enabled, alpha, grid, backend)
        class(md_driver), intent(in)            :: self
        logical,          intent(out)           :: enabled
        real(dp),         intent(out)           :: alpha
        integer,          intent(out)           :: grid(3)
        character(len=*), optional, intent(out) :: backend

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        if (present(backend)) then
            call self%system%pme_parameters(enabled, alpha, grid, backend)
        else
            call self%system%pme_parameters(enabled, alpha, grid)
        end if
    end subroutine md_driver_pme_parameters

    subroutine md_driver_neighbor_statistics(self, pair_count, rebuild_count, cell_count, skin)
        class(md_driver), intent(in)  :: self
        integer,          intent(out) :: pair_count, rebuild_count, cell_count
        real(dp),         intent(out) :: skin

        if (.not. self%is_constructed) error stop 'md_driver is not constructed'
        call self%system%neighbor_statistics(pair_count, rebuild_count, cell_count, skin)
    end subroutine md_driver_neighbor_statistics

    subroutine write_header(output_unit)
        integer, intent(in) :: output_unit

        write(output_unit, '(A)') &
            '# step          kinetic               LJ          Coulomb             bond            angle'// &
            '           proper         improper        potential            total      temperature'// &
            '         pressure       |momentum|'
    end subroutine write_header

    subroutine write_sample(output_unit, step, values)
        integer,              intent(in) :: output_unit, step
        type(md_observables), intent(in) :: values

        write(output_unit, '(I8,12(1X,ES16.8))') step, values%kinetic_energy, &
            values%lennard_jones_energy, values%coulomb_energy, values%bond_energy, &
            values%angle_energy, values%proper_energy, values%improper_energy, &
            values%potential_energy, values%total_energy, values%temperature, values%pressure, &
            sqrt(sum(values%momentum**2))
    end subroutine write_sample

    subroutine md_driver_kill(self)
        class(md_driver), intent(inout) :: self

        if (allocated(self%system)) then
            call self%system%kill()
            deallocate(self%system)
        end if
        self%dt = 0.0_dp
        self%nsteps = 0
        self%sample_every = 0
        self%current_step = 0
        self%current_time = 0.0_dp
        self%is_constructed = .false.
    end subroutine md_driver_kill

    subroutine md_driver_finalize(self)
        type(md_driver), intent(inout) :: self

        call self%kill()
    end subroutine md_driver_finalize

end module md_driver_module
