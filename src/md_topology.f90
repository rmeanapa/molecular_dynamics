module md_topology_module
    use md_kinds, only: dp
    implicit none
    private

    integer, parameter :: name_length = 32

    public :: md_topology

    type :: md_topology
        private
        integer                                 :: n_atoms = 0
        character(len=name_length), allocatable :: atom_names(:)
        character(len=name_length), allocatable :: atom_types(:)
        character(len=name_length), allocatable :: residue_names(:)
        real(dp), allocatable                   :: charges(:)
        integer, allocatable                    :: residue_ids(:)
        integer, allocatable                    :: molecule_ids(:)
        integer, allocatable                    :: bonds(:,:)
        integer, allocatable                    :: angles(:,:)
        integer, allocatable                    :: dihedrals(:,:)
        integer, allocatable                    :: impropers(:,:)
        integer, allocatable                    :: exclusions(:,:)
        integer, allocatable                    :: pairs14(:,:)
        integer, allocatable                    :: constraints(:,:)
        real(dp), allocatable                   :: constraint_distances(:)
        integer, allocatable                    :: rigid_waters(:,:)
        real(dp), allocatable                   :: water_oh_distances(:)
        real(dp), allocatable                   :: water_hh_distances(:)
        real(dp)                                :: lj14_scale      = 1.0_dp
        real(dp)                                :: coulomb14_scale = 1.0_dp
        logical                                 :: is_constructed  = .false.
    contains
        procedure :: new                   => md_topology_new
        procedure :: atom_count            => md_topology_atom_count
        procedure :: atom                  => md_topology_atom
        procedure :: atom_type             => md_topology_atom_type
        procedure :: charge                => md_topology_charge
        procedure :: bond_count            => md_topology_bond_count
        procedure :: angle_count           => md_topology_angle_count
        procedure :: dihedral_count        => md_topology_dihedral_count
        procedure :: improper_count        => md_topology_improper_count
        procedure :: exclusion_count       => md_topology_exclusion_count
        procedure :: pair14_count          => md_topology_pair14_count
        procedure :: constraint_count      => md_topology_constraint_count
        procedure :: rigid_water_count     => md_topology_rigid_water_count
        procedure :: constrained_dof_count => md_topology_constrained_dof_count
        procedure :: bond                  => md_topology_bond
        procedure :: angle                 => md_topology_angle
        procedure :: dihedral              => md_topology_dihedral
        procedure :: improper              => md_topology_improper
        procedure :: exclusion             => md_topology_exclusion
        procedure :: pair14                => md_topology_pair14
        procedure :: constraint            => md_topology_constraint
        procedure :: rigid_water           => md_topology_rigid_water
        procedure :: pair_is_constrained   => md_topology_pair_is_constrained
        procedure :: angle_is_rigid        => md_topology_angle_is_rigid
        procedure :: pair_scales           => md_topology_pair_scales
        procedure :: nonbonded_scales      => md_topology_nonbonded_scales
        procedure :: loaded                => md_topology_loaded
        procedure :: kill                  => md_topology_kill
        final :: md_topology_finalize
    end type md_topology

contains

    subroutine md_topology_new(self, atom_names, atom_types, charges, residue_names, residue_ids, &
            molecule_ids, bonds, angles, dihedrals, impropers, exclusions, pairs14, lj14_scale, &
            coulomb14_scale, constraints, constraint_distances, rigid_waters, &
            water_oh_distances, water_hh_distances)
        class(md_topology), intent(inout)        :: self
        character(len=*),   intent(in)           :: atom_names(:), atom_types(:), residue_names(:)
        real(dp),           intent(in)           :: charges(:)
        integer,            intent(in)           :: residue_ids(:), molecule_ids(:)
        integer,            optional, intent(in) :: bonds(:,:), angles(:,:), dihedrals(:,:), impropers(:,:)
        integer,            optional, intent(in) :: exclusions(:,:), pairs14(:,:)
        real(dp),           optional, intent(in) :: lj14_scale, coulomb14_scale
        integer,            optional, intent(in) :: constraints(:,:), rigid_waters(:,:)
        real(dp),           optional, intent(in) :: constraint_distances(:)
        real(dp),           optional, intent(in) :: water_oh_distances(:), water_hh_distances(:)
        integer                           :: i, j, n

        call self%kill()
        n = size(atom_names)
        if (n < 1) error stop 'topology requires at least one atom'
        if (size(atom_types) /= n .or. size(charges) /= n .or. size(residue_names) /= n .or. &
                size(residue_ids) /= n .or. size(molecule_ids) /= n) then
            error stop 'topology atom arrays must have equal sizes'
        end if
        if (any(len_trim(atom_names) == 0)) error stop 'topology atom names must not be empty'
        if (any(len_trim(atom_types) == 0)) error stop 'topology atom types must not be empty'
        if (any(len_trim(residue_names) == 0)) error stop 'topology residue names must not be empty'
        if (any(residue_ids < 1)) error stop 'topology residue ids must be positive'
        if (any(molecule_ids < 1)) error stop 'topology molecule ids must be positive'

        self%n_atoms = n
        allocate(self%atom_names(n), self%atom_types(n), self%charges(n), self%residue_names(n), &
            self%residue_ids(n), self%molecule_ids(n))
        self%atom_names = atom_names
        self%atom_types = atom_types
        self%charges = charges
        self%residue_names = residue_names
        self%residue_ids = residue_ids
        self%molecule_ids = molecule_ids

        call copy_connectivity(bonds, 2, n, 'bond', self%bonds)
        call copy_connectivity(angles, 3, n, 'angle', self%angles)
        call copy_connectivity(dihedrals, 4, n, 'dihedral', self%dihedrals)
        call copy_connectivity(impropers, 4, n, 'improper', self%impropers)
        call copy_connectivity(exclusions, 2, n, 'exclusion', self%exclusions)
        call copy_connectivity(pairs14, 2, n, '1-4 pair', self%pairs14)
        if (present(constraints) .neqv. present(constraint_distances)) then
            error stop 'constraint pairs and distances must be provided together'
        end if
        call copy_connectivity(constraints, 2, n, 'constraint', self%constraints)
        allocate(self%constraint_distances(size(self%constraints, 2)))
        if (present(constraint_distances)) then
            if (size(constraint_distances) /= size(self%constraints, 2)) then
                error stop 'constraint distance count does not match constraint pairs'
            end if
            if (any(constraint_distances <= 0.0_dp)) error stop 'constraint distances must be positive'
            self%constraint_distances = constraint_distances
        end if

        if ((present(rigid_waters) .neqv. present(water_oh_distances)) .or. &
                (present(rigid_waters) .neqv. present(water_hh_distances))) then
            error stop 'rigid waters require O-H and H-H distances'
        end if
        call copy_connectivity(rigid_waters, 3, n, 'rigid water', self%rigid_waters)
        allocate(self%water_oh_distances(size(self%rigid_waters, 2)), &
            self%water_hh_distances(size(self%rigid_waters, 2)))
        if (present(rigid_waters)) then
            if (size(water_oh_distances) /= size(self%rigid_waters, 2) .or. &
                    size(water_hh_distances) /= size(self%rigid_waters, 2)) then
                error stop 'rigid-water distance counts do not match water records'
            end if
            if (any(water_oh_distances <= 0.0_dp) .or. any(water_hh_distances <= 0.0_dp) .or. &
                    any(water_hh_distances >= 2.0_dp * water_oh_distances)) then
                error stop 'rigid-water geometry is invalid'
            end if
            self%water_oh_distances = water_oh_distances
            self%water_hh_distances = water_hh_distances
        end if

        do i = 1, size(self%constraints, 2)
            do j = i + 1, size(self%constraints, 2)
                if (unordered_pair_matches(self%constraints(:, i), self%constraints(1, j), &
                        self%constraints(2, j))) error stop 'duplicate constraint pair'
            end do
            do j = 1, size(self%rigid_waters, 2)
                if (water_contains_pair(self%rigid_waters(:, j), self%constraints(:, i))) then
                    error stop 'constraint pair duplicates a rigid-water pair'
                end if
            end do
        end do
        do i = 1, size(self%rigid_waters, 2)
            do j = i + 1, size(self%rigid_waters, 2)
                if (any_water_atom_matches(self%rigid_waters(:, i), self%rigid_waters(:, j))) then
                    error stop 'rigid-water records must not share atoms'
                end if
            end do
        end do

        if (present(lj14_scale)) self%lj14_scale = lj14_scale
        if (present(coulomb14_scale)) self%coulomb14_scale = coulomb14_scale
        if (self%lj14_scale < 0.0_dp .or. self%coulomb14_scale < 0.0_dp) then
            error stop 'topology 1-4 scale factors must be non-negative'
        end if
        self%is_constructed = .true.
    end subroutine md_topology_new

    subroutine copy_connectivity(source, width, n_atoms, label, destination)
        integer,          optional, intent(in)     :: source(:,:)
        integer,          intent(in)               :: width, n_atoms
        character(len=*), intent(in)               :: label
        integer,          allocatable, intent(out) :: destination(:,:)
        integer                           :: i, j

        if (.not. present(source)) then
            allocate(destination(width, 0))
            return
        end if
        if (size(source, 1) /= width) error stop trim(label)//' records have the wrong width'
        if (any(source < 1) .or. any(source > n_atoms)) error stop trim(label)//' atom index is out of range'
        do j = 1, size(source, 2)
            do i = 1, width - 1
                if (any(source(i + 1:width, j) == source(i, j))) then
                    error stop trim(label)//' record repeats an atom'
                end if
            end do
        end do
        allocate(destination, source=source)
    end subroutine copy_connectivity

    integer function md_topology_atom_count(self)
        class(md_topology), intent(in) :: self

        md_topology_atom_count = self%n_atoms
    end function md_topology_atom_count

    subroutine md_topology_atom(self, i, atom_name, atom_type, charge, residue_name, residue_id, molecule_id)
        class(md_topology), intent(in)  :: self
        integer,            intent(in)  :: i
        character(len=*),   intent(out) :: atom_name, atom_type, residue_name
        real(dp),           intent(out) :: charge
        integer,            intent(out) :: residue_id, molecule_id

        call require_atom(self, i)
        atom_name = self%atom_names(i)
        atom_type = self%atom_types(i)
        charge = self%charges(i)
        residue_name = self%residue_names(i)
        residue_id = self%residue_ids(i)
        molecule_id = self%molecule_ids(i)
    end subroutine md_topology_atom

    function md_topology_atom_type(self, i) result(value)
        class(md_topology), intent(in) :: self
        integer,            intent(in) :: i
        character(len=name_length)     :: value

        call require_atom(self, i)
        value = self%atom_types(i)
    end function md_topology_atom_type

    real(dp) function md_topology_charge(self, i)
        class(md_topology), intent(in) :: self
        integer,            intent(in) :: i

        call require_atom(self, i)
        md_topology_charge = self%charges(i)
    end function md_topology_charge

    integer function md_topology_bond_count(self)
        class(md_topology), intent(in) :: self
        md_topology_bond_count = connection_count(self%bonds)
    end function md_topology_bond_count

    integer function md_topology_angle_count(self)
        class(md_topology), intent(in) :: self
        md_topology_angle_count = connection_count(self%angles)
    end function md_topology_angle_count

    integer function md_topology_dihedral_count(self)
        class(md_topology), intent(in) :: self
        md_topology_dihedral_count = connection_count(self%dihedrals)
    end function md_topology_dihedral_count

    integer function md_topology_improper_count(self)
        class(md_topology), intent(in) :: self
        md_topology_improper_count = connection_count(self%impropers)
    end function md_topology_improper_count

    integer function md_topology_exclusion_count(self)
        class(md_topology), intent(in) :: self
        md_topology_exclusion_count = connection_count(self%exclusions)
    end function md_topology_exclusion_count

    integer function md_topology_pair14_count(self)
        class(md_topology), intent(in) :: self
        md_topology_pair14_count = connection_count(self%pairs14)
    end function md_topology_pair14_count

    integer function md_topology_constraint_count(self)
        class(md_topology), intent(in) :: self
        md_topology_constraint_count = connection_count(self%constraints)
    end function md_topology_constraint_count

    integer function md_topology_rigid_water_count(self)
        class(md_topology), intent(in) :: self
        md_topology_rigid_water_count = connection_count(self%rigid_waters)
    end function md_topology_rigid_water_count

    integer function md_topology_constrained_dof_count(self)
        class(md_topology), intent(in) :: self
        md_topology_constrained_dof_count = self%constraint_count() + 3 * self%rigid_water_count()
    end function md_topology_constrained_dof_count

    integer function connection_count(connections)
        integer, allocatable, intent(in) :: connections(:,:)

        if (allocated(connections)) then
            connection_count = size(connections, 2)
        else
            connection_count = 0
        end if
    end function connection_count

    subroutine md_topology_bond(self, i, atoms)
        class(md_topology), intent(in)  :: self
        integer,            intent(in)  :: i
        integer,            intent(out) :: atoms(2)
        call get_connection(self%bonds, i, atoms, 'bond')
    end subroutine md_topology_bond

    subroutine md_topology_angle(self, i, atoms)
        class(md_topology), intent(in)  :: self
        integer,            intent(in)  :: i
        integer,            intent(out) :: atoms(3)
        call get_connection(self%angles, i, atoms, 'angle')
    end subroutine md_topology_angle

    subroutine md_topology_dihedral(self, i, atoms)
        class(md_topology), intent(in)  :: self
        integer,            intent(in)  :: i
        integer,            intent(out) :: atoms(4)
        call get_connection(self%dihedrals, i, atoms, 'dihedral')
    end subroutine md_topology_dihedral

    subroutine md_topology_improper(self, i, atoms)
        class(md_topology), intent(in)  :: self
        integer,            intent(in)  :: i
        integer,            intent(out) :: atoms(4)
        call get_connection(self%impropers, i, atoms, 'improper')
    end subroutine md_topology_improper

    subroutine md_topology_exclusion(self, i, atoms)
        class(md_topology), intent(in)  :: self
        integer,            intent(in)  :: i
        integer,            intent(out) :: atoms(2)
        call get_connection(self%exclusions, i, atoms, 'exclusion')
    end subroutine md_topology_exclusion

    subroutine md_topology_pair14(self, i, atoms)
        class(md_topology), intent(in)  :: self
        integer,            intent(in)  :: i
        integer,            intent(out) :: atoms(2)
        call get_connection(self%pairs14, i, atoms, '1-4 pair')
    end subroutine md_topology_pair14

    subroutine md_topology_constraint(self, i, atoms, distance)
        class(md_topology), intent(in)  :: self
        integer,            intent(in)  :: i
        integer,            intent(out) :: atoms(2)
        real(dp),           intent(out) :: distance

        call get_connection(self%constraints, i, atoms, 'constraint')
        distance = self%constraint_distances(i)
    end subroutine md_topology_constraint

    subroutine md_topology_rigid_water(self, i, atoms, oh_distance, hh_distance)
        class(md_topology), intent(in)  :: self
        integer,            intent(in)  :: i
        integer,            intent(out) :: atoms(3)
        real(dp),           intent(out) :: oh_distance, hh_distance

        call get_connection(self%rigid_waters, i, atoms, 'rigid water')
        oh_distance = self%water_oh_distances(i)
        hh_distance = self%water_hh_distances(i)
    end subroutine md_topology_rigid_water

    logical function md_topology_pair_is_constrained(self, first_atom, second_atom)
        class(md_topology), intent(in) :: self
        integer,            intent(in) :: first_atom, second_atom
        integer                        :: i

        call require_atom(self, first_atom)
        call require_atom(self, second_atom)
        md_topology_pair_is_constrained = .false.
        do i = 1, size(self%constraints, 2)
            if (unordered_pair_matches(self%constraints(:, i), first_atom, second_atom)) then
                md_topology_pair_is_constrained = .true.
                return
            end if
        end do
        do i = 1, size(self%rigid_waters, 2)
            if (water_contains_pair(self%rigid_waters(:, i), [first_atom, second_atom])) then
                md_topology_pair_is_constrained = .true.
                return
            end if
        end do
    end function md_topology_pair_is_constrained

    logical function md_topology_angle_is_rigid(self, atoms)
        class(md_topology), intent(in) :: self
        integer,            intent(in) :: atoms(3)
        integer                        :: i, j

        do i = 1, 3
            call require_atom(self, atoms(i))
        end do
        md_topology_angle_is_rigid = .false.
        do i = 1, size(self%rigid_waters, 2)
            if (all([(any(self%rigid_waters(:, i) == atoms(j)), j = 1, 3)])) then
                md_topology_angle_is_rigid = .true.
                return
            end if
        end do
    end function md_topology_angle_is_rigid

    subroutine get_connection(connections, i, atoms, label)
        integer,          intent(in)  :: connections(:,:), i
        integer,          intent(out) :: atoms(:)
        character(len=*), intent(in)  :: label

        if (i < 1 .or. i > size(connections, 2)) error stop trim(label)//' index is out of range'
        if (size(atoms) /= size(connections, 1)) error stop trim(label)//' output has the wrong width'
        atoms = connections(:, i)
    end subroutine get_connection

    subroutine md_topology_pair_scales(self, lj_scale, coulomb_scale)
        class(md_topology), intent(in)  :: self
        real(dp),           intent(out) :: lj_scale, coulomb_scale

        if (.not. self%is_constructed) error stop 'topology is not constructed'
        lj_scale = self%lj14_scale
        coulomb_scale = self%coulomb14_scale
    end subroutine md_topology_pair_scales

    subroutine md_topology_nonbonded_scales(self, first_atom, second_atom, lj_scale, coulomb_scale)
        class(md_topology), intent(in)  :: self
        integer,            intent(in)  :: first_atom, second_atom
        real(dp),           intent(out) :: lj_scale, coulomb_scale
        integer                        :: i

        call require_atom(self, first_atom)
        call require_atom(self, second_atom)
        if (first_atom == second_atom) error stop 'nonbonded pair needs two different atoms'
        lj_scale = 1.0_dp
        coulomb_scale = 1.0_dp
        do i = 1, size(self%exclusions, 2)
            if (unordered_pair_matches(self%exclusions(:, i), first_atom, second_atom)) then
                lj_scale = 0.0_dp
                coulomb_scale = 0.0_dp
                return
            end if
        end do
        do i = 1, size(self%pairs14, 2)
            if (unordered_pair_matches(self%pairs14(:, i), first_atom, second_atom)) then
                lj_scale = self%lj14_scale
                coulomb_scale = self%coulomb14_scale
                return
            end if
        end do
    end subroutine md_topology_nonbonded_scales

    logical function unordered_pair_matches(pair, first_atom, second_atom)
        integer, intent(in) :: pair(2), first_atom, second_atom
        unordered_pair_matches = all(pair == [first_atom, second_atom]) .or. &
            all(pair == [second_atom, first_atom])
    end function unordered_pair_matches

    logical function water_contains_pair(water, pair)
        integer, intent(in) :: water(3), pair(2)
        water_contains_pair = (any(water == pair(1)) .and. any(water == pair(2)))
    end function water_contains_pair

    logical function any_water_atom_matches(first, second)
        integer, intent(in) :: first(3), second(3)
        integer             :: i
        any_water_atom_matches = .false.
        do i = 1, 3
            if (any(second == first(i))) then
                any_water_atom_matches = .true.
                return
            end if
        end do
    end function any_water_atom_matches

    logical function md_topology_loaded(self)
        class(md_topology), intent(in) :: self
        md_topology_loaded = self%is_constructed
    end function md_topology_loaded

    subroutine require_atom(self, i)
        class(md_topology), intent(in) :: self
        integer,            intent(in) :: i

        if (.not. self%is_constructed) error stop 'topology is not constructed'
        if (i < 1 .or. i > self%n_atoms) error stop 'topology atom index is out of range'
    end subroutine require_atom

    subroutine md_topology_kill(self)
        class(md_topology), intent(inout) :: self

        if (allocated(self%atom_names)) deallocate(self%atom_names)
        if (allocated(self%atom_types)) deallocate(self%atom_types)
        if (allocated(self%residue_names)) deallocate(self%residue_names)
        if (allocated(self%charges)) deallocate(self%charges)
        if (allocated(self%residue_ids)) deallocate(self%residue_ids)
        if (allocated(self%molecule_ids)) deallocate(self%molecule_ids)
        if (allocated(self%bonds)) deallocate(self%bonds)
        if (allocated(self%angles)) deallocate(self%angles)
        if (allocated(self%dihedrals)) deallocate(self%dihedrals)
        if (allocated(self%impropers)) deallocate(self%impropers)
        if (allocated(self%exclusions)) deallocate(self%exclusions)
        if (allocated(self%pairs14)) deallocate(self%pairs14)
        if (allocated(self%constraints)) deallocate(self%constraints)
        if (allocated(self%constraint_distances)) deallocate(self%constraint_distances)
        if (allocated(self%rigid_waters)) deallocate(self%rigid_waters)
        if (allocated(self%water_oh_distances)) deallocate(self%water_oh_distances)
        if (allocated(self%water_hh_distances)) deallocate(self%water_hh_distances)
        self%n_atoms = 0
        self%lj14_scale = 1.0_dp
        self%coulomb14_scale = 1.0_dp
        self%is_constructed = .false.
    end subroutine md_topology_kill

    subroutine md_topology_finalize(self)
        type(md_topology), intent(inout) :: self
        call self%kill()
    end subroutine md_topology_finalize

end module md_topology_module
