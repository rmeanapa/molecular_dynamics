module md_system_module
    use md_kinds,                    only: dp
    use md_box_module,               only: md_box
    use md_force_field_module,       only: force_field
    use md_constraint_solver_module, only: md_constraint_result, md_constraint_solver
    use md_neighbor_list_module,     only: md_neighbor_list
    use md_pme_module,               only: md_pme_solver
    use md_topology_module,          only: md_topology
    implicit none
    private

    public :: md_observables, md_system

    type :: md_observables
        real(dp)          :: kinetic_energy        = 0.0_dp
        real(dp)          :: lennard_jones_energy  = 0.0_dp
        real(dp)          :: coulomb_energy        = 0.0_dp
        real(dp)          :: bond_energy           = 0.0_dp
        real(dp)          :: angle_energy          = 0.0_dp
        real(dp)          :: proper_energy         = 0.0_dp
        real(dp)          :: improper_energy       = 0.0_dp
        real(dp)          :: potential_energy      = 0.0_dp
        real(dp)          :: total_energy          = 0.0_dp
        real(dp)          :: temperature           = 0.0_dp
        real(dp)          :: momentum(3)           = 0.0_dp
        real(dp)          :: kinetic_tensor(3, 3)  = 0.0_dp
        real(dp)          :: virial_tensor(3, 3)   = 0.0_dp
        real(dp)          :: pressure_tensor(3, 3) = 0.0_dp
        real(dp)          :: pressure              = 0.0_dp
        real(dp)          :: volume                = 0.0_dp
        logical           :: pressure_is_complete  = .true.
        character(len=32) :: pressure_units        = ''
    end type md_observables

    type :: md_system
        private
        integer                                 :: n = 0
        type(md_box)                            :: box
        real(dp)                                :: cutoff               = 0.0_dp
        real(dp)                                :: potential_energy     = 0.0_dp
        real(dp)                                :: lennard_jones_energy = 0.0_dp
        real(dp)                                :: coulomb_energy       = 0.0_dp
        real(dp)                                :: bond_energy          = 0.0_dp
        real(dp)                                :: angle_energy         = 0.0_dp
        real(dp)                                :: proper_energy        = 0.0_dp
        real(dp)                                :: improper_energy      = 0.0_dp
        real(dp)                                :: virial_tensor(3, 3)  = 0.0_dp
        type(force_field), allocatable          :: field
        type(md_topology), allocatable          :: topology
        type(md_neighbor_list), allocatable     :: neighbors
        type(md_constraint_solver), allocatable :: constraints
        type(md_pme_solver), allocatable        :: pme
        real(dp), allocatable                   :: position(:,:)
        real(dp), allocatable                   :: velocity(:,:)
        real(dp), allocatable                   :: force(:,:)
        real(dp), allocatable                   :: mass(:)
        real(dp), allocatable                   :: charge(:)
        integer, allocatable                    :: particle_type(:)
        logical                                 :: is_constructed = .false.
    contains
        procedure          :: new                        => md_system_new
        procedure          :: new_triclinic              => md_system_new_triclinic
        procedure          :: step                       => md_system_step
        procedure          :: observables                => md_system_observables
        procedure          :: particle                   => md_system_particle
        procedure          :: configuration              => md_system_configuration
        procedure          :: phase_space                => md_system_phase_space
        procedure          :: set_positions              => md_system_set_positions
        procedure          :: set_velocities             => md_system_set_velocities
        procedure          :: set_state                  => md_system_set_state
        procedure          :: set_box_state              => md_system_set_box_state
        procedure          :: scale_box                  => md_system_scale_box
        procedure          :: apply_position_constraints => md_system_apply_position_constraints
        procedure          :: apply_velocity_constraints => md_system_apply_velocity_constraints
        procedure          :: constraint_count           => md_system_constraint_count
        procedure          :: thermal_degrees_of_freedom => md_system_thermal_degrees_of_freedom
        procedure          :: box_vectors                => md_system_box_vectors
        procedure          :: volume                     => md_system_volume
        procedure          :: boltzmann_constant         => md_system_boltzmann_constant
        procedure          :: pressure_conversion        => md_system_pressure_conversion
        procedure          :: size                       => md_system_size
        procedure          :: neighbor_statistics        => md_system_neighbor_statistics
        procedure          :: enable_pme                 => md_system_enable_pme
        procedure          :: disable_pme                => md_system_disable_pme
        procedure          :: pme_parameters             => md_system_pme_parameters
        procedure          :: kill                       => md_system_kill
        procedure, private :: compute_forces             => md_system_compute_forces
        procedure, private :: compute_nonbonded          => md_system_compute_nonbonded
        procedure, private :: compute_bonds              => md_system_compute_bonds
        procedure, private :: compute_angles             => md_system_compute_angles
        procedure, private :: compute_torsions           => md_system_compute_torsions
        final :: md_system_finalize
    end type md_system

contains

    subroutine md_system_new(self, positions, velocities, box_length, topology, field, neighbor_skin)
        class(md_system),  intent(inout)        :: self
        real(dp),          intent(in)           :: positions(:,:), velocities(:,:)
        real(dp),          intent(in)           :: box_length
        type(md_topology), intent(in)           :: topology
        type(force_field), intent(in)           :: field
        real(dp),          optional, intent(in) :: neighbor_skin
        type(md_box)                    :: box

        call box%new(box_length)
        if (present(neighbor_skin)) then
            call md_system_new_box(self, positions, velocities, box, topology, field, neighbor_skin)
        else
            call md_system_new_box(self, positions, velocities, box, topology, field)
        end if
    end subroutine md_system_new

    subroutine md_system_new_triclinic(self, positions, velocities, box_vectors, topology, &
            field, neighbor_skin)
        class(md_system),  intent(inout)        :: self
        real(dp),          intent(in)           :: positions(:,:), velocities(:,:), box_vectors(3, 3)
        type(md_topology), intent(in)           :: topology
        type(force_field), intent(in)           :: field
        real(dp),          optional, intent(in) :: neighbor_skin
        type(md_box)                    :: box

        call box%new(box_vectors)
        if (present(neighbor_skin)) then
            call md_system_new_box(self, positions, velocities, box, topology, field, neighbor_skin)
        else
            call md_system_new_box(self, positions, velocities, box, topology, field)
        end if
    end subroutine md_system_new_triclinic

    subroutine md_system_new_box(self, positions, velocities, box, topology, field, neighbor_skin)
        class(md_system),  intent(inout)        :: self
        real(dp),          intent(in)           :: positions(:,:), velocities(:,:)
        type(md_box),      intent(in)           :: box
        type(md_topology), intent(in)           :: topology
        type(force_field), intent(in)           :: field
        real(dp),          optional, intent(in) :: neighbor_skin
        integer                         :: i, n, type_id
        real(dp)                        :: skin

        call self%kill()

        if (size(positions, 1) /= 3 .or. size(velocities, 1) /= 3) then
            error stop 'positions and velocities must have shape (3,n)'
        end if
        if (size(positions, 2) /= size(velocities, 2)) then
            error stop 'positions and velocities must contain the same particles'
        end if

        if (.not. topology%loaded()) error stop 'topology must be constructed before constructing the system'
        n = topology%atom_count()
        if (n < 2) error stop 'molecular dynamics requires at least two particles'
        if (size(positions, 2) /= n) error stop 'coordinate count does not match the topology'
        if (.not. box%loaded()) error stop 'simulation box must be constructed'
        if (.not. field%loaded()) error stop 'force field must be loaded before constructing the system'
        if (field%cutoff() > 0.5_dp * box%minimum_height()) then
            error stop 'cutoff must not exceed half the minimum box height'
        end if
        self%n          = n
        self%box        = box
        self%cutoff     = field%cutoff()

        allocate(self%field, source=field)
        allocate(self%topology, source=topology)
        allocate(self%position(3, n), self%velocity(3, n), self%force(3, n), self%mass(n), &
            self%charge(n), self%particle_type(n))
        self%position = positions
        call self%box%wrap_positions(self%position)
        self%velocity = velocities
        do i = 1, n
            type_id = self%field%type_index(self%topology%atom_type(i))
            if (type_id == 0) then
                write(*, '(A,A)') 'Unknown force-field atom type: ', trim(self%topology%atom_type(i))
                error stop 1
            end if
            self%particle_type(i) = type_id
            self%mass(i) = self%field%mass(type_id)
            self%charge(i) = self%topology%charge(i)
        end do

        skin = 0.1_dp * self%cutoff
        if (present(neighbor_skin)) skin = neighbor_skin
        allocate(self%neighbors)
        call self%neighbors%new(self%position, self%box, self%cutoff, skin)
        allocate(self%constraints)
        call self%constraints%new(self%topology)
        if (3 * self%n - 3 - self%constraints%constrained_dof_count() < 1) then
            error stop 'constraints leave no thermal degrees of freedom'
        end if

        self%is_constructed = .true.
        call self%compute_forces()
    end subroutine md_system_new_box

    subroutine md_system_step(self, dt)
        class(md_system), intent(inout) :: self
        real(dp),         intent(in)    :: dt
        integer                         :: i

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        if (dt <= 0.0_dp) error stop 'timestep must be positive'
        if (self%constraints%constraint_count() > 0) then
            error stop 'md_system%step cannot advance constraints; use the constrained integrator'
        end if

        do i = 1, self%n
            self%velocity(:, i) = self%velocity(:, i) + 0.5_dp * dt * self%force(:, i) / self%mass(i)
            self%position(:, i) = self%box%wrap_position(self%position(:, i) + dt * self%velocity(:, i))
        end do

        call self%compute_forces()

        do i = 1, self%n
            self%velocity(:, i) = self%velocity(:, i) + 0.5_dp * dt * self%force(:, i) / self%mass(i)
        end do
    end subroutine md_system_step

    function md_system_observables(self) result(values)
        class(md_system), intent(in) :: self
        type(md_observables)         :: values
        integer                      :: i
        real(dp)                     :: total_mass, center_of_mass_energy, thermal_kinetic_energy
        real(dp)                     :: center_of_mass_velocity(3), thermal_velocity(3), pressure_conversion

        if (.not. self%is_constructed) error stop 'md_system is not constructed'

        do i = 1, self%n
            values%kinetic_energy = values%kinetic_energy + &
                0.5_dp * self%mass(i) * sum(self%velocity(:, i)**2)
            values%momentum = values%momentum + self%mass(i) * self%velocity(:, i)
        end do
        values%potential_energy = self%potential_energy
        values%lennard_jones_energy = self%lennard_jones_energy
        values%coulomb_energy = self%coulomb_energy
        values%bond_energy = self%bond_energy
        values%angle_energy = self%angle_energy
        values%proper_energy = self%proper_energy
        values%improper_energy = self%improper_energy
        values%total_energy = values%kinetic_energy + values%potential_energy
        total_mass = sum(self%mass)
        center_of_mass_velocity = values%momentum / total_mass
        do i = 1, self%n
            thermal_velocity = self%velocity(:, i) - center_of_mass_velocity
            values%kinetic_tensor = values%kinetic_tensor + &
                self%mass(i) * outer_product(thermal_velocity, thermal_velocity)
        end do
        center_of_mass_energy = sum(values%momentum**2) / (2.0_dp * total_mass)
        thermal_kinetic_energy = max(0.0_dp, values%kinetic_energy - center_of_mass_energy)
        values%temperature = 2.0_dp * thermal_kinetic_energy / &
            (real(self%thermal_degrees_of_freedom(), dp) * self%field%boltzmann_constant())
        values%virial_tensor = self%virial_tensor
        values%volume = self%box%volume()
        pressure_conversion = self%field%pressure_conversion()
        values%pressure_tensor = pressure_conversion * &
            (values%kinetic_tensor + values%virial_tensor) / values%volume
        values%pressure = (values%pressure_tensor(1, 1) + values%pressure_tensor(2, 2) + &
            values%pressure_tensor(3, 3)) / 3.0_dp
        values%pressure_is_complete = self%constraint_count() == 0
        values%pressure_units = self%field%pressure_units()
    end function md_system_observables

    subroutine md_system_particle(self, i, position, velocity, force)
        class(md_system), intent(in)  :: self
        integer,          intent(in)  :: i
        real(dp),         intent(out) :: position(3), velocity(3), force(3)

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        if (i < 1 .or. i > self%n) error stop 'particle index is out of range'

        position = self%position(:, i)
        velocity = self%velocity(:, i)
        force    = self%force(:, i)
    end subroutine md_system_particle

    subroutine md_system_configuration(self, positions, forces, potential_energy)
        class(md_system), intent(in)  :: self
        real(dp),         intent(out) :: positions(:,:), forces(:,:), potential_energy

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        if (size(positions, 1) /= 3 .or. size(positions, 2) /= self%n .or. &
                size(forces, 1) /= 3 .or. size(forces, 2) /= self%n) then
            error stop 'configuration arrays must have shape (3,n)'
        end if
        positions = self%position
        forces = self%force
        potential_energy = self%potential_energy
    end subroutine md_system_configuration

    subroutine md_system_phase_space(self, positions, velocities, forces, masses, &
            boltzmann_constant)
        class(md_system), intent(in)  :: self
        real(dp),         intent(out) :: positions(:,:), velocities(:,:), forces(:,:), masses(:)
        real(dp),         intent(out) :: boltzmann_constant

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        if (size(positions, 1) /= 3 .or. size(positions, 2) /= self%n .or. &
                size(velocities, 1) /= 3 .or. size(velocities, 2) /= self%n .or. &
                size(forces, 1) /= 3 .or. size(forces, 2) /= self%n .or. &
                size(masses) /= self%n) then
            error stop 'phase-space arrays have incompatible shapes'
        end if
        positions = self%position
        velocities = self%velocity
        forces = self%force
        masses = self%mass
        boltzmann_constant = self%field%boltzmann_constant()
    end subroutine md_system_phase_space

    subroutine md_system_set_positions(self, positions)
        class(md_system), intent(inout) :: self
        real(dp),         intent(in)    :: positions(:,:)

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        if (size(positions, 1) /= 3 .or. size(positions, 2) /= self%n) then
            error stop 'new positions must have shape (3,n)'
        end if
        self%position = positions
        call self%box%wrap_positions(self%position)
        call self%compute_forces()
    end subroutine md_system_set_positions

    subroutine md_system_set_velocities(self, velocities)
        class(md_system), intent(inout) :: self
        real(dp),         intent(in)    :: velocities(:,:)

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        if (size(velocities, 1) /= 3 .or. size(velocities, 2) /= self%n) then
            error stop 'new velocities must have shape (3,n)'
        end if
        self%velocity = velocities
    end subroutine md_system_set_velocities

    subroutine md_system_set_state(self, positions, velocities)
        class(md_system), intent(inout) :: self
        real(dp),         intent(in)    :: positions(:,:), velocities(:,:)

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        if (size(positions, 1) /= 3 .or. size(positions, 2) /= self%n .or. &
                size(velocities, 1) /= 3 .or. size(velocities, 2) /= self%n) then
            error stop 'new phase-space arrays must have shape (3,n)'
        end if
        self%position = positions
        call self%box%wrap_positions(self%position)
        self%velocity = velocities
        call self%compute_forces()
    end subroutine md_system_set_state

    subroutine md_system_set_box_state(self, positions, box_vectors)
        class(md_system), intent(inout) :: self
        real(dp),         intent(in)    :: positions(:,:), box_vectors(3, 3)
        type(md_box)                    :: new_box
        real(dp)                        :: skin

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        if (size(positions, 1) /= 3 .or. size(positions, 2) /= self%n) then
            error stop 'box-state positions must have shape (3,n)'
        end if
        call new_box%new(box_vectors)
        if (self%cutoff > 0.5_dp * new_box%minimum_height()) then
            error stop 'rescaled box is too small for the force-field cutoff'
        end if
        skin = self%neighbors%skin()
        self%box = new_box
        self%position = positions
        call self%box%wrap_positions(self%position)
        call self%neighbors%kill()
        call self%neighbors%new(self%position, self%box, self%cutoff, skin)
        call self%compute_forces()
    end subroutine md_system_set_box_state

    subroutine md_system_scale_box(self, scale, applied)
        class(md_system), intent(inout) :: self
        real(dp),         intent(in)    :: scale
        logical,          intent(out)   :: applied
        type(md_box)                    :: candidate_box
        real(dp)                        :: vectors(3, 3)

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        if (scale <= 0.0_dp) error stop 'box scale factor must be positive'
        call self%box%vectors(vectors)
        vectors = scale * vectors
        call candidate_box%new(vectors)
        if (self%cutoff > 0.5_dp * candidate_box%minimum_height()) then
            applied = .false.
            return
        end if
        call self%set_box_state(scale * self%position, vectors)
        applied = .true.
    end subroutine md_system_scale_box

    subroutine md_system_apply_position_constraints(self, positions, tolerance, &
            maximum_iterations, corrections, result)
        class(md_system),           intent(in)    :: self
        real(dp),                   intent(inout) :: positions(:,:)
        real(dp),                   intent(in)    :: tolerance
        integer,                    intent(in)    :: maximum_iterations
        real(dp),                   intent(out)   :: corrections(:,:)
        type(md_constraint_result), intent(out)   :: result

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        call self%constraints%apply_positions(positions, self%mass, self%box, &
            tolerance, maximum_iterations, corrections, result)
    end subroutine md_system_apply_position_constraints

    subroutine md_system_apply_velocity_constraints(self, positions, velocities, tolerance, &
            maximum_iterations, result)
        class(md_system),           intent(in)    :: self
        real(dp),                   intent(in)    :: positions(:,:)
        real(dp),                   intent(inout) :: velocities(:,:)
        real(dp),                   intent(in)    :: tolerance
        integer,                    intent(in)    :: maximum_iterations
        type(md_constraint_result), intent(out)   :: result

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        call self%constraints%apply_velocities(positions, velocities, self%mass, &
            self%box, tolerance, maximum_iterations, result)
    end subroutine md_system_apply_velocity_constraints

    integer function md_system_constraint_count(self)
        class(md_system), intent(in) :: self
        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        md_system_constraint_count = self%constraints%constraint_count()
    end function md_system_constraint_count

    integer function md_system_thermal_degrees_of_freedom(self)
        class(md_system), intent(in) :: self
        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        md_system_thermal_degrees_of_freedom = 3 * self%n - 3 - &
            self%constraints%constrained_dof_count()
    end function md_system_thermal_degrees_of_freedom

    subroutine md_system_box_vectors(self, vectors)
        class(md_system), intent(in)  :: self
        real(dp),         intent(out) :: vectors(3, 3)
        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        call self%box%vectors(vectors)
    end subroutine md_system_box_vectors

    real(dp) function md_system_volume(self)
        class(md_system), intent(in) :: self
        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        md_system_volume = self%box%volume()
    end function md_system_volume

    real(dp) function md_system_boltzmann_constant(self)
        class(md_system), intent(in) :: self
        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        md_system_boltzmann_constant = self%field%boltzmann_constant()
    end function md_system_boltzmann_constant

    real(dp) function md_system_pressure_conversion(self)
        class(md_system), intent(in) :: self
        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        md_system_pressure_conversion = self%field%pressure_conversion()
    end function md_system_pressure_conversion

    integer function md_system_size(self)
        class(md_system), intent(in) :: self

        md_system_size = self%n
    end function md_system_size

    subroutine md_system_neighbor_statistics(self, pair_count, rebuild_count, cell_count, skin)
        class(md_system), intent(in)  :: self
        integer,          intent(out) :: pair_count, rebuild_count, cell_count
        real(dp),         intent(out) :: skin

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        pair_count = self%neighbors%pair_count()
        rebuild_count = self%neighbors%rebuild_count()
        cell_count = self%neighbors%cell_count()
        skin = self%neighbors%skin()
    end subroutine md_system_neighbor_statistics

    subroutine md_system_enable_pme(self, alpha, grid, backend)
        class(md_system),                  intent(inout) :: self
        real(dp),                          intent(in)    :: alpha
        integer,                           intent(in)    :: grid(3)
        character(len=*), optional,        intent(in)    :: backend

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        if (allocated(self%pme)) then
            call self%pme%kill()
            deallocate(self%pme)
        end if
        allocate(self%pme)
        if (present(backend)) then
            call self%pme%new(alpha, grid, backend)
        else
            call self%pme%new(alpha, grid)
        end if
        call self%compute_forces()
    end subroutine md_system_enable_pme

    subroutine md_system_disable_pme(self)
        class(md_system), intent(inout) :: self

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        if (allocated(self%pme)) then
            call self%pme%kill()
            deallocate(self%pme)
            call self%compute_forces()
        end if
    end subroutine md_system_disable_pme

    subroutine md_system_pme_parameters(self, enabled, alpha, grid, backend)
        class(md_system), intent(in)            :: self
        logical,          intent(out)           :: enabled
        real(dp),         intent(out)           :: alpha
        integer,          intent(out)           :: grid(3)
        character(len=*), optional, intent(out) :: backend

        if (.not. self%is_constructed) error stop 'md_system is not constructed'
        enabled = allocated(self%pme)
        alpha = 0.0_dp
        grid = 0
        if (present(backend)) backend = ''
        if (enabled) then
            alpha = self%pme%alpha()
            call self%pme%grid(grid)
            if (present(backend)) backend = self%pme%backend()
        end if
    end subroutine md_system_pme_parameters

    subroutine md_system_compute_forces(self)
        class(md_system), intent(inout) :: self

        self%force = 0.0_dp
        self%potential_energy = 0.0_dp
        self%lennard_jones_energy = 0.0_dp
        self%coulomb_energy = 0.0_dp
        self%bond_energy = 0.0_dp
        self%angle_energy = 0.0_dp
        self%proper_energy = 0.0_dp
        self%improper_energy = 0.0_dp
        self%virial_tensor = 0.0_dp
        call self%neighbors%update(self%position)
        call self%compute_nonbonded()
        call self%compute_bonds()
        call self%compute_angles()
        call self%compute_torsions(.false.)
        call self%compute_torsions(.true.)
        self%potential_energy = self%lennard_jones_energy + self%coulomb_energy + &
            self%bond_energy + self%angle_energy + self%proper_energy + self%improper_energy
    end subroutine md_system_compute_forces

    subroutine md_system_compute_nonbonded(self)
        class(md_system), intent(inout) :: self
        real(dp)                        :: displacement(3), pair_force(3), reciprocal_virial(3, 3)
        real(dp), allocatable           :: reciprocal_force(:,:), pair_forces(:,:), pair_displacements(:,:)
        real(dp), allocatable           :: pair_lj_energy(:), pair_coulomb_energy(:)
        integer, allocatable            :: pair_atoms(:,:)
        logical, allocatable            :: invalid_overlap(:)
        real(dp)                        :: r2, r, sr2, sr6, sr12
        real(dp)                        :: src2, src6, src12, potential_cutoff, force_cutoff
        real(dp)                        :: force_magnitude, overlap2, epsilon_lj, sigma_lj
        real(dp)                        :: lj_scale, coulomb_scale, charge_product, coulomb_prefactor
        real(dp)                        :: coulomb_force, coulomb_force_cutoff, coulomb_potential
        real(dp)                        :: alpha, gaussian, coulomb_constant
        integer                         :: i, j, pair_index, pair_count
        logical                         :: pme_active

        pair_count = self%neighbors%pair_count()
        allocate(pair_atoms(2, pair_count), pair_forces(3, pair_count), &
            pair_displacements(3, pair_count), pair_lj_energy(pair_count), &
            pair_coulomb_energy(pair_count), invalid_overlap(pair_count))
        pair_forces = 0.0_dp
        pair_displacements = 0.0_dp
        pair_lj_energy = 0.0_dp
        pair_coulomb_energy = 0.0_dp
        invalid_overlap = .false.
        do pair_index = 1, pair_count
            call self%neighbors%pair(pair_index, pair_atoms(1, pair_index), &
                pair_atoms(2, pair_index))
        end do
        pme_active = allocated(self%pme)
        alpha = 0.0_dp
        if (pme_active) alpha = self%pme%alpha()
        coulomb_constant = self%field%coulomb_constant()

        !$omp parallel do default(shared) schedule(static) &
        !$omp& private(i,j,lj_scale,coulomb_scale,charge_product,epsilon_lj,sigma_lj, &
        !$omp& overlap2,displacement,r2,r,pair_force,src2,src6,src12,potential_cutoff, &
        !$omp& force_cutoff,sr2,sr6,sr12,force_magnitude,coulomb_prefactor,gaussian, &
        !$omp& coulomb_force,coulomb_force_cutoff,coulomb_potential)
        do pair_index = 1, pair_count
            i = pair_atoms(1, pair_index)
            j = pair_atoms(2, pair_index)
            call self%topology%nonbonded_scales(i, j, lj_scale, coulomb_scale)
            charge_product = self%charge(i) * self%charge(j)
            if (lj_scale <= 0.0_dp .and. coulomb_scale <= 0.0_dp) cycle
            call self%field%pair_parameters(self%particle_type(i), self%particle_type(j), &
                epsilon_lj, sigma_lj)
            overlap2 = epsilon(1.0_dp) * sigma_lj**2
            displacement = self%box%minimum_image(self%position(:, i) - self%position(:, j))
            r2 = sum(displacement**2)
            if (r2 <= overlap2) then
                invalid_overlap(pair_index) = .true.
                cycle
            end if
            if (r2 >= self%cutoff**2) cycle

            r = sqrt(r2)
            pair_force = 0.0_dp
            if (lj_scale > 0.0_dp) then
                src2 = (sigma_lj / self%cutoff)**2
                src6 = src2**3
                src12 = src6**2
                potential_cutoff = 4.0_dp * epsilon_lj * (src12 - src6)
                force_cutoff = 24.0_dp * epsilon_lj * (2.0_dp * src12 - src6) / self%cutoff
                sr2 = sigma_lj**2 / r2
                sr6 = sr2**3
                sr12 = sr6**2
                force_magnitude = 24.0_dp * epsilon_lj * (2.0_dp * sr12 - sr6) / r - force_cutoff
                pair_force = pair_force + lj_scale * (force_magnitude / r) * displacement
                pair_lj_energy(pair_index) = lj_scale * &
                    (4.0_dp * epsilon_lj * (sr12 - sr6) - potential_cutoff + &
                    (r - self%cutoff) * force_cutoff)
            end if
            if (coulomb_scale > 0.0_dp) then
                coulomb_prefactor = coulomb_constant * charge_product
                if (pme_active) then
                    gaussian = exp(-(alpha * r)**2)
                    coulomb_force = coulomb_prefactor * (erfc(alpha * r) / r2 + &
                        2.0_dp * alpha * gaussian / (sqrt(acos(-1.0_dp)) * r))
                    coulomb_potential = coulomb_prefactor * erfc(alpha * r) / r
                else
                    coulomb_force_cutoff = coulomb_prefactor / self%cutoff**2
                    coulomb_force = coulomb_prefactor / r2 - coulomb_force_cutoff
                    coulomb_potential = coulomb_prefactor / r - coulomb_prefactor / &
                        self%cutoff + (r - self%cutoff) * coulomb_force_cutoff
                end if
                pair_force = pair_force + coulomb_scale * (coulomb_force / r) * displacement
                pair_coulomb_energy(pair_index) = coulomb_scale * coulomb_potential
            end if
            pair_forces(:, pair_index) = pair_force
            pair_displacements(:, pair_index) = displacement
        end do
        !$omp end parallel do

        if (any(invalid_overlap)) error stop 'two particles occupy the same position'
        do pair_index = 1, pair_count
            i = pair_atoms(1, pair_index)
            j = pair_atoms(2, pair_index)
            self%force(:, i) = self%force(:, i) + pair_forces(:, pair_index)
            self%force(:, j) = self%force(:, j) - pair_forces(:, pair_index)
            self%lennard_jones_energy = self%lennard_jones_energy + pair_lj_energy(pair_index)
            self%coulomb_energy = self%coulomb_energy + pair_coulomb_energy(pair_index)
            self%virial_tensor = self%virial_tensor + &
                outer_product(pair_displacements(:, pair_index), pair_forces(:, pair_index))
        end do

        if (pme_active) then
            allocate(reciprocal_force(3, self%n))
            call self%pme%compute_reciprocal(self%position, self%charge, self%box, &
                self%topology, self%field%coulomb_constant(), coulomb_potential, &
                reciprocal_force, reciprocal_virial)
            self%coulomb_energy = self%coulomb_energy + coulomb_potential
            self%force = self%force + reciprocal_force
            self%virial_tensor = self%virial_tensor + reciprocal_virial
        end if
    end subroutine md_system_compute_nonbonded

    subroutine md_system_compute_bonds(self)
        class(md_system), intent(inout) :: self
        integer                         :: atoms(2), i
        real(dp)                        :: displacement(3), distance, equilibrium, force_constant
        real(dp)                        :: delta, pair_force(3)

        do i = 1, self%topology%bond_count()
            call self%topology%bond(i, atoms)
            if (self%topology%pair_is_constrained(atoms(1), atoms(2))) cycle
            call self%field%bond_parameters(self%particle_type(atoms(1)), &
                self%particle_type(atoms(2)), equilibrium, force_constant)
            displacement = self%box%minimum_image(self%position(:, atoms(1)) - &
                self%position(:, atoms(2)))
            distance = sqrt(sum(displacement**2))
            if (distance <= tiny(1.0_dp)) error stop 'bond has zero length'
            delta = distance - equilibrium
            pair_force = -force_constant * delta * displacement / distance
            self%force(:, atoms(1)) = self%force(:, atoms(1)) + pair_force
            self%force(:, atoms(2)) = self%force(:, atoms(2)) - pair_force
            self%virial_tensor = self%virial_tensor + outer_product(displacement, pair_force)
            self%bond_energy = self%bond_energy + 0.5_dp * force_constant * delta**2
        end do
    end subroutine md_system_compute_bonds

    subroutine md_system_compute_angles(self)
        class(md_system), intent(inout) :: self
        integer                         :: atoms(3), types(3), i
        real(dp)                        :: first_vector(3), second_vector(3), first_unit(3), second_unit(3)
        real(dp)                        :: first_length, second_length, cosine, sine, theta
        real(dp)                        :: equilibrium, force_constant, derivative, first_force(3), third_force(3)

        do i = 1, self%topology%angle_count()
            call self%topology%angle(i, atoms)
            if (self%topology%angle_is_rigid(atoms)) cycle
            types = self%particle_type(atoms)
            call self%field%angle_parameters(types, equilibrium, force_constant)
            first_vector = self%box%minimum_image(self%position(:, atoms(1)) - &
                self%position(:, atoms(2)))
            second_vector = self%box%minimum_image(self%position(:, atoms(3)) - &
                self%position(:, atoms(2)))
            first_length = sqrt(sum(first_vector**2))
            second_length = sqrt(sum(second_vector**2))
            if (first_length <= tiny(1.0_dp) .or. second_length <= tiny(1.0_dp)) then
                error stop 'angle has a zero-length arm'
            end if
            first_unit = first_vector / first_length
            second_unit = second_vector / second_length
            cosine = max(-1.0_dp, min(1.0_dp, dot_product(first_unit, second_unit)))
            sine = sqrt(max(0.0_dp, 1.0_dp - cosine**2))
            if (sine <= sqrt(epsilon(1.0_dp))) error stop 'angle force is singular'
            theta = acos(cosine)
            derivative = force_constant * (theta - equilibrium)
            first_force = derivative * (second_unit - cosine * first_unit) / (first_length * sine)
            third_force = derivative * (first_unit - cosine * second_unit) / (second_length * sine)
            self%force(:, atoms(1)) = self%force(:, atoms(1)) + first_force
            self%force(:, atoms(2)) = self%force(:, atoms(2)) - first_force - third_force
            self%force(:, atoms(3)) = self%force(:, atoms(3)) + third_force
            self%virial_tensor = self%virial_tensor + outer_product(first_vector, first_force) + &
                outer_product(second_vector, third_force)
            self%angle_energy = self%angle_energy + &
                0.5_dp * force_constant * (theta - equilibrium)**2
        end do
    end subroutine md_system_compute_angles

    subroutine md_system_compute_torsions(self, improper)
        class(md_system), intent(inout) :: self
        logical,          intent(in)    :: improper
        integer                         :: atoms(4), types(4), i, term, nterms, periodicity
        real(dp)                        :: first_vector(3), middle_vector(3), third_vector(3)
        real(dp)                        :: first_cross(3), second_cross(3), force_a(3), force_d(3), correction(3)
        real(dp)                        :: middle_norm, first_cross2, second_cross2, middle2
        real(dp)                        :: first_factor, second_factor, angle, phase, force_constant, derivative

        if (improper) then
            nterms = self%topology%improper_count()
        else
            nterms = self%topology%dihedral_count()
        end if
        do i = 1, nterms
            if (improper) then
                call self%topology%improper(i, atoms)
            else
                call self%topology%dihedral(i, atoms)
            end if
            types = self%particle_type(atoms)
            first_vector = self%box%minimum_image(self%position(:, atoms(1)) - &
                self%position(:, atoms(2)))
            middle_vector = self%box%minimum_image(self%position(:, atoms(3)) - &
                self%position(:, atoms(2)))
            third_vector = self%box%minimum_image(self%position(:, atoms(3)) - &
                self%position(:, atoms(4)))
            first_cross = cross_product(first_vector, middle_vector)
            second_cross = cross_product(middle_vector, third_vector)
            first_cross2 = sum(first_cross**2)
            second_cross2 = sum(second_cross**2)
            middle2 = sum(middle_vector**2)
            if (first_cross2 <= epsilon(1.0_dp) .or. &
                    second_cross2 <= epsilon(1.0_dp) .or. middle2 <= epsilon(1.0_dp)) then
                error stop 'torsion geometry is singular'
            end if
            middle_norm = sqrt(middle2)
            angle = atan2(middle_norm * dot_product(first_vector, second_cross), &
                dot_product(first_cross, second_cross))
            if (improper) then
                nterms = self%field%improper_term_count(types)
            else
                nterms = self%field%proper_term_count(types)
            end if
            if (nterms < 1) error stop 'missing torsion parameters'
            do term = 1, nterms
                if (improper) then
                    call self%field%improper_parameters(types, term, periodicity, phase, force_constant)
                else
                    call self%field%proper_parameters(types, term, periodicity, phase, force_constant)
                end if
                derivative = -force_constant * real(periodicity, dp) * &
                    sin(real(periodicity, dp) * angle - phase)
                force_a = (-derivative * middle_norm / first_cross2) * first_cross
                force_d = (derivative * middle_norm / second_cross2) * second_cross
                first_factor = dot_product(first_vector, middle_vector) / middle2
                second_factor = dot_product(third_vector, middle_vector) / middle2
                correction = first_factor * force_a - second_factor * force_d
                self%force(:, atoms(1)) = self%force(:, atoms(1)) + force_a
                self%force(:, atoms(2)) = self%force(:, atoms(2)) - force_a + correction
                self%force(:, atoms(3)) = self%force(:, atoms(3)) - force_d - correction
                self%force(:, atoms(4)) = self%force(:, atoms(4)) + force_d
                self%virial_tensor = self%virial_tensor + outer_product(first_vector, force_a) + &
                    outer_product(middle_vector, -force_d - correction) + &
                    outer_product(middle_vector - third_vector, force_d)
                if (improper) then
                    self%improper_energy = self%improper_energy + force_constant * &
                        (1.0_dp + cos(real(periodicity, dp) * angle - phase))
                else
                    self%proper_energy = self%proper_energy + force_constant * &
                        (1.0_dp + cos(real(periodicity, dp) * angle - phase))
                end if
            end do
        end do
    end subroutine md_system_compute_torsions

    pure function cross_product(first, second) result(product)
        real(dp), intent(in) :: first(3), second(3)
        real(dp)             :: product(3)
        product = [first(2) * second(3) - first(3) * second(2), &
            first(3) * second(1) - first(1) * second(3), &
            first(1) * second(2) - first(2) * second(1)]
    end function cross_product

    pure function outer_product(first, second) result(product)
        real(dp), intent(in) :: first(3), second(3)
        real(dp)             :: product(3, 3)
        integer              :: i, j

        do j = 1, 3
            do i = 1, 3
                product(i, j) = first(i) * second(j)
            end do
        end do
    end function outer_product

    subroutine md_system_kill(self)
        class(md_system), intent(inout) :: self

        if (allocated(self%position)) deallocate(self%position)
        if (allocated(self%velocity)) deallocate(self%velocity)
        if (allocated(self%force)) deallocate(self%force)
        if (allocated(self%mass)) deallocate(self%mass)
        if (allocated(self%charge)) deallocate(self%charge)
        if (allocated(self%particle_type)) deallocate(self%particle_type)
        if (allocated(self%field)) then
            call self%field%kill()
            deallocate(self%field)
        end if
        if (allocated(self%topology)) then
            call self%topology%kill()
            deallocate(self%topology)
        end if
        if (allocated(self%neighbors)) then
            call self%neighbors%kill()
            deallocate(self%neighbors)
        end if
        if (allocated(self%constraints)) then
            call self%constraints%kill()
            deallocate(self%constraints)
        end if
        if (allocated(self%pme)) then
            call self%pme%kill()
            deallocate(self%pme)
        end if
        self%n                = 0
        call self%box%kill()
        self%cutoff           = 0.0_dp
        self%potential_energy = 0.0_dp
        self%lennard_jones_energy = 0.0_dp
        self%coulomb_energy = 0.0_dp
        self%bond_energy = 0.0_dp
        self%angle_energy = 0.0_dp
        self%proper_energy = 0.0_dp
        self%improper_energy = 0.0_dp
        self%virial_tensor = 0.0_dp
        self%is_constructed   = .false.
    end subroutine md_system_kill

    subroutine md_system_finalize(self)
        type(md_system), intent(inout) :: self

        call self%kill()
    end subroutine md_system_finalize

end module md_system_module
