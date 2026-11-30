module md_structure_io_module
    use, intrinsic :: iso_fortran_env, only: error_unit
    use md_kinds,                      only: dp
    use md_topology_module,            only: md_topology
    implicit none
    private

    integer, parameter :: name_length  = 32
    integer, parameter :: token_length = 64

    public :: read_coordinates, write_coordinates
    public :: read_topology, write_topology

contains

    subroutine write_coordinates(filename, positions, box_vectors, velocities)
        character(len=*), intent(in)           :: filename
        real(dp),         intent(in)           :: positions(:,:), box_vectors(3, 3)
        real(dp),         optional, intent(in) :: velocities(:,:)
        integer                        :: unit, ios, atom, row, n

        if (size(positions, 1) /= 3 .or. size(positions, 2) < 1) then
            error stop 'coordinate positions must have shape (3,n) with n positive'
        end if
        n = size(positions, 2)
        if (present(velocities)) then
            if (size(velocities, 1) /= 3 .or. size(velocities, 2) /= n) then
                error stop 'coordinate velocities must have the same shape as positions'
            end if
        end if

        open(newunit=unit, file=filename, status='replace', action='write', &
            form='formatted', iostat=ios)
        if (ios /= 0) call structure_io_error(filename, 'cannot open coordinates for writing')
        write(unit, '(A)') 'molecular_dynamics_coordinates 1'
        write(unit, '(A,1X,I0)') 'atoms', n
        write(unit, '(A,1X,L1)') 'velocities', present(velocities)
        write(unit, '(A)') 'box'
        do row = 1, 3
            write(unit, '(3(ES26.17E3,1X))') box_vectors(row, :)
        end do
        write(unit, '(A)') 'state'
        do atom = 1, n
            if (present(velocities)) then
                write(unit, '(I0,1X,6(ES26.17E3,1X))') atom, positions(:, atom), velocities(:, atom)
            else
                write(unit, '(I0,1X,3(ES26.17E3,1X))') atom, positions(:, atom)
            end if
        end do
        write(unit, '(A)') 'end_coordinates'
        close(unit)
    end subroutine write_coordinates

    subroutine read_coordinates(filename, positions, velocities, box_vectors, has_velocities)
        character(len=*), intent(in)               :: filename
        real(dp),         allocatable, intent(out) :: positions(:,:), velocities(:,:)
        real(dp),         intent(out)              :: box_vectors(3, 3)
        logical,          optional, intent(out)    :: has_velocities
        character(len=token_length)        :: label
        logical                            :: file_has_velocities
        integer                            :: unit, ios, version, n, atom, atom_index, row

        open(newunit=unit, file=filename, status='old', action='read', &
            form='formatted', iostat=ios)
        if (ios /= 0) call structure_io_error(filename, 'cannot open coordinates for reading')
        read(unit, *, iostat=ios) label, version
        if (ios /= 0 .or. trim(label) /= 'molecular_dynamics_coordinates' .or. version /= 1) then
            call structure_io_error(filename, 'unsupported coordinate header')
        end if
        call read_labeled_count(unit, 'atoms', n)
        if (n < 1) error stop 'coordinate atom count must be positive'
        read(unit, *, iostat=ios) label, file_has_velocities
        if (ios /= 0 .or. trim(label) /= 'velocities') then
            error stop 'coordinate velocity-presence record is missing'
        end if
        call require_label(unit, 'box', 'coordinate box record is missing')
        do row = 1, 3
            read(unit, *, iostat=ios) box_vectors(row, :)
            if (ios /= 0) error stop 'invalid coordinate box vectors'
        end do
        call require_label(unit, 'state', 'coordinate state record is missing')
        allocate(positions(3, n), velocities(3, n))
        velocities = 0.0_dp
        do atom = 1, n
            if (file_has_velocities) then
                read(unit, *, iostat=ios) atom_index, positions(:, atom), velocities(:, atom)
            else
                read(unit, *, iostat=ios) atom_index, positions(:, atom)
            end if
            if (ios /= 0 .or. atom_index /= atom) error stop 'invalid coordinate atom record'
        end do
        call require_label(unit, 'end_coordinates', 'coordinate terminator is missing')
        close(unit)
        if (present(has_velocities)) has_velocities = file_has_velocities
    end subroutine read_coordinates

    subroutine write_topology(filename, topology)
        character(len=*),  intent(in) :: filename
        type(md_topology), intent(in) :: topology
        character(len=name_length)    :: atom_name, atom_type, residue_name
        real(dp)                      :: charge, lj14_scale, coulomb14_scale, distance, oh_distance, hh_distance
        integer                       :: unit, ios, i, residue_id, molecule_id, atoms2(2), atoms3(3), atoms4(4)

        if (.not. topology%loaded()) error stop 'cannot write an unconstructed topology'
        open(newunit=unit, file=filename, status='replace', action='write', &
            form='formatted', iostat=ios)
        if (ios /= 0) call structure_io_error(filename, 'cannot open topology for writing')
        write(unit, '(A)') 'molecular_dynamics_topology 1'
        write(unit, '(A,1X,I0)') 'atoms', topology%atom_count()
        call topology%pair_scales(lj14_scale, coulomb14_scale)
        write(unit, '(A,2(1X,ES26.17E3))') 'scales14', lj14_scale, coulomb14_scale
        write(unit, '(A)') 'atom_records'
        do i = 1, topology%atom_count()
            call topology%atom(i, atom_name, atom_type, charge, residue_name, residue_id, molecule_id)
            write(unit, '(I0,1X,A,1X,A,1X,ES26.17E3,1X,A,1X,I0,1X,I0)') i, &
                trim(atom_name), trim(atom_type), charge, trim(residue_name), residue_id, molecule_id
        end do

        write(unit, '(A,1X,I0)') 'bonds', topology%bond_count()
        do i = 1, topology%bond_count()
            call topology%bond(i, atoms2)
            write(unit, '(3(I0,1X))') i, atoms2
        end do
        write(unit, '(A,1X,I0)') 'angles', topology%angle_count()
        do i = 1, topology%angle_count()
            call topology%angle(i, atoms3)
            write(unit, '(4(I0,1X))') i, atoms3
        end do
        write(unit, '(A,1X,I0)') 'dihedrals', topology%dihedral_count()
        do i = 1, topology%dihedral_count()
            call topology%dihedral(i, atoms4)
            write(unit, '(5(I0,1X))') i, atoms4
        end do
        write(unit, '(A,1X,I0)') 'impropers', topology%improper_count()
        do i = 1, topology%improper_count()
            call topology%improper(i, atoms4)
            write(unit, '(5(I0,1X))') i, atoms4
        end do
        write(unit, '(A,1X,I0)') 'exclusions', topology%exclusion_count()
        do i = 1, topology%exclusion_count()
            call topology%exclusion(i, atoms2)
            write(unit, '(3(I0,1X))') i, atoms2
        end do
        write(unit, '(A,1X,I0)') 'pairs14', topology%pair14_count()
        do i = 1, topology%pair14_count()
            call topology%pair14(i, atoms2)
            write(unit, '(3(I0,1X))') i, atoms2
        end do
        write(unit, '(A,1X,I0)') 'constraints', topology%constraint_count()
        do i = 1, topology%constraint_count()
            call topology%constraint(i, atoms2, distance)
            write(unit, '(3(I0,1X),ES26.17E3)') i, atoms2, distance
        end do
        write(unit, '(A,1X,I0)') 'rigid_waters', topology%rigid_water_count()
        do i = 1, topology%rigid_water_count()
            call topology%rigid_water(i, atoms3, oh_distance, hh_distance)
            write(unit, '(4(I0,1X),2(ES26.17E3,1X))') i, atoms3, oh_distance, hh_distance
        end do
        write(unit, '(A)') 'end_topology'
        close(unit)
    end subroutine write_topology

    subroutine read_topology(filename, topology)
        character(len=*),  intent(in)    :: filename
        type(md_topology), intent(inout) :: topology
        character(len=token_length)             :: label
        character(len=name_length), allocatable :: atom_names(:), atom_types(:), residue_names(:)
        real(dp), allocatable                   :: charges(:), constraint_distances(:)
        real(dp), allocatable                   :: water_oh_distances(:), water_hh_distances(:)
        integer, allocatable                    :: residue_ids(:), molecule_ids(:)
        integer, allocatable                    :: bonds(:,:), angles(:,:), dihedrals(:,:), impropers(:,:)
        integer, allocatable                    :: exclusions(:,:), pairs14(:,:), constraints(:,:), rigid_waters(:,:)
        real(dp)                                :: lj14_scale, coulomb14_scale
        integer                                 :: unit, ios, version, n, i, record_index

        open(newunit=unit, file=filename, status='old', action='read', &
            form='formatted', iostat=ios)
        if (ios /= 0) call structure_io_error(filename, 'cannot open topology for reading')
        read(unit, *, iostat=ios) label, version
        if (ios /= 0 .or. trim(label) /= 'molecular_dynamics_topology' .or. version /= 1) then
            call structure_io_error(filename, 'unsupported topology header')
        end if
        call read_labeled_count(unit, 'atoms', n)
        if (n < 1) error stop 'topology file atom count must be positive'
        read(unit, *, iostat=ios) label, lj14_scale, coulomb14_scale
        if (ios /= 0 .or. trim(label) /= 'scales14') error stop 'topology 1-4 scales are missing'
        call require_label(unit, 'atom_records', 'topology atom records are missing')
        allocate(atom_names(n), atom_types(n), charges(n), residue_names(n), &
            residue_ids(n), molecule_ids(n))
        do i = 1, n
            read(unit, *, iostat=ios) record_index, atom_names(i), atom_types(i), charges(i), &
                residue_names(i), residue_ids(i), molecule_ids(i)
            if (ios /= 0 .or. record_index /= i) error stop 'invalid topology atom record'
        end do

        call read_connectivity(unit, 'bonds', 2, bonds)
        call read_connectivity(unit, 'angles', 3, angles)
        call read_connectivity(unit, 'dihedrals', 4, dihedrals)
        call read_connectivity(unit, 'impropers', 4, impropers)
        call read_connectivity(unit, 'exclusions', 2, exclusions)
        call read_connectivity(unit, 'pairs14', 2, pairs14)
        call read_constraints(unit, constraints, constraint_distances)
        call read_rigid_waters(unit, rigid_waters, water_oh_distances, water_hh_distances)
        call require_label(unit, 'end_topology', 'topology terminator is missing')
        close(unit)

        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, molecule_ids, &
            bonds=bonds, angles=angles, dihedrals=dihedrals, impropers=impropers, &
            exclusions=exclusions, pairs14=pairs14, lj14_scale=lj14_scale, &
            coulomb14_scale=coulomb14_scale, constraints=constraints, &
            constraint_distances=constraint_distances, rigid_waters=rigid_waters, &
            water_oh_distances=water_oh_distances, water_hh_distances=water_hh_distances)
    end subroutine read_topology

    subroutine read_connectivity(unit, expected_label, width, connections)
        integer,          intent(in)               :: unit, width
        character(len=*), intent(in)               :: expected_label
        integer,          allocatable, intent(out) :: connections(:,:)
        integer                           :: count, i, ios, record_index

        call read_labeled_count(unit, expected_label, count)
        if (count < 0) error stop 'topology connectivity count must not be negative'
        allocate(connections(width, count))
        do i = 1, count
            read(unit, *, iostat=ios) record_index, connections(:, i)
            if (ios /= 0 .or. record_index /= i) error stop 'invalid topology connectivity record'
        end do
    end subroutine read_connectivity

    subroutine read_constraints(unit, constraints, distances)
        integer,  intent(in)               :: unit
        integer,  allocatable, intent(out) :: constraints(:,:)
        real(dp), allocatable, intent(out) :: distances(:)
        integer                            :: count, i, ios, record_index

        call read_labeled_count(unit, 'constraints', count)
        if (count < 0) error stop 'topology constraint count must not be negative'
        allocate(constraints(2, count), distances(count))
        do i = 1, count
            read(unit, *, iostat=ios) record_index, constraints(:, i), distances(i)
            if (ios /= 0 .or. record_index /= i) error stop 'invalid topology constraint record'
        end do
    end subroutine read_constraints

    subroutine read_rigid_waters(unit, rigid_waters, oh_distances, hh_distances)
        integer,  intent(in)               :: unit
        integer,  allocatable, intent(out) :: rigid_waters(:,:)
        real(dp), allocatable, intent(out) :: oh_distances(:), hh_distances(:)
        integer                            :: count, i, ios, record_index

        call read_labeled_count(unit, 'rigid_waters', count)
        if (count < 0) error stop 'topology rigid-water count must not be negative'
        allocate(rigid_waters(3, count), oh_distances(count), hh_distances(count))
        do i = 1, count
            read(unit, *, iostat=ios) record_index, rigid_waters(:, i), oh_distances(i), hh_distances(i)
            if (ios /= 0 .or. record_index /= i) error stop 'invalid topology rigid-water record'
        end do
    end subroutine read_rigid_waters

    subroutine read_labeled_count(unit, expected_label, count)
        integer,          intent(in)  :: unit
        character(len=*), intent(in)  :: expected_label
        integer,          intent(out) :: count
        character(len=token_length)  :: label
        integer                      :: ios

        read(unit, *, iostat=ios) label, count
        if (ios /= 0 .or. trim(label) /= trim(expected_label)) then
            error stop 'missing or invalid structure-file count record'
        end if
    end subroutine read_labeled_count

    subroutine require_label(unit, expected_label, message)
        integer,          intent(in) :: unit
        character(len=*), intent(in) :: expected_label, message
        character(len=token_length)  :: label
        integer                      :: ios

        read(unit, *, iostat=ios) label
        if (ios /= 0 .or. trim(label) /= trim(expected_label)) error stop message
    end subroutine require_label

    subroutine structure_io_error(filename, message)
        character(len=*), intent(in) :: filename, message
        write(error_unit, '(A,A,A,A)') 'I/O error for ', trim(filename), ': ', trim(message)
        error stop 1
    end subroutine structure_io_error

end module md_structure_io_module
