module md_force_field_module
    use, intrinsic :: iso_fortran_env, only: error_unit
    use md_kinds,                      only: dp
    implicit none
    private

    integer, parameter  :: type_name_length   = 32
    integer, parameter  :: label_length       = 32
    real(dp), parameter :: degrees_to_radians = acos(-1.0_dp) / 180.0_dp

    public :: force_field

    type :: atom_type_parameters
        character(len=type_name_length) :: name       = ''
        real(dp)                        :: mass       = 0.0_dp
        real(dp)                        :: epsilon_lj = 0.0_dp
        real(dp)                        :: sigma_lj   = 0.0_dp
    end type atom_type_parameters

    type :: bond_type_parameters
        integer  :: types(2)       = 0
        real(dp) :: equilibrium    = 0.0_dp
        real(dp) :: force_constant = 0.0_dp
    end type bond_type_parameters

    type :: angle_type_parameters
        integer  :: types(3)       = 0
        real(dp) :: equilibrium    = 0.0_dp
        real(dp) :: force_constant = 0.0_dp
    end type angle_type_parameters

    type :: torsion_type_parameters
        integer  :: types(4)       = 0
        integer  :: periodicity    = 0
        real(dp) :: phase          = 0.0_dp
        real(dp) :: force_constant = 0.0_dp
    end type torsion_type_parameters

    type :: force_field
        private
        real(dp)                                   :: cutoff_value = 0.0_dp
        character(len=label_length)                :: mixing_rule  = ''
        character(len=label_length)                :: unit_system  = ''
        type(atom_type_parameters), allocatable    :: atom_types(:)
        type(bond_type_parameters), allocatable    :: bond_types(:)
        type(angle_type_parameters), allocatable   :: angle_types(:)
        type(torsion_type_parameters), allocatable :: proper_types(:)
        type(torsion_type_parameters), allocatable :: improper_types(:)
        logical                                    :: is_constructed = .false.
    contains
        procedure :: read                     => force_field_read
        procedure :: type_index               => force_field_type_index
        procedure :: type_count               => force_field_type_count
        procedure :: mass                     => force_field_mass
        procedure :: cutoff                   => force_field_cutoff
        procedure :: units                    => force_field_units
        procedure :: boltzmann_constant       => force_field_boltzmann_constant
        procedure :: coulomb_constant         => force_field_coulomb_constant
        procedure :: pressure_conversion      => force_field_pressure_conversion
        procedure :: pressure_units           => force_field_pressure_units
        procedure :: pair_parameters          => force_field_pair_parameters
        procedure :: bond_parameter_count     => force_field_bond_parameter_count
        procedure :: angle_parameter_count    => force_field_angle_parameter_count
        procedure :: proper_parameter_count   => force_field_proper_parameter_count
        procedure :: improper_parameter_count => force_field_improper_parameter_count
        procedure :: bond_parameters          => force_field_bond_parameters
        procedure :: angle_parameters         => force_field_angle_parameters
        procedure :: proper_term_count        => force_field_proper_term_count
        procedure :: improper_term_count      => force_field_improper_term_count
        procedure :: proper_parameters        => force_field_proper_parameters
        procedure :: improper_parameters      => force_field_improper_parameters
        procedure :: loaded                   => force_field_loaded
        procedure :: kill                     => force_field_kill
        final :: force_field_finalize
    end type force_field

contains

    subroutine force_field_read(self, filename)
        class(force_field), intent(inout) :: self
        character(len=*),   intent(in)    :: filename
        integer                           :: counts(5)

        call self%kill()
        call scan_force_field(self, filename, counts)
        allocate(self%atom_types(counts(1)), self%bond_types(counts(2)), &
            self%angle_types(counts(3)), self%proper_types(counts(4)), &
            self%improper_types(counts(5)))
        call read_atom_types(self, filename)
        call read_bonded_types(self, filename)
        self%is_constructed = .true.
    end subroutine force_field_read

    subroutine scan_force_field(self, filename, counts)
        class(force_field), intent(inout) :: self
        character(len=*),   intent(in)    :: filename
        integer,            intent(out)   :: counts(5)
        character(len=512)                :: line
        character(len=64)                 :: keyword, value
        integer                           :: unit, ios, line_number, version
        logical                           :: saw_header, saw_units, saw_cutoff, saw_mixing

        counts = 0
        saw_header = .false.
        saw_units = .false.
        saw_cutoff = .false.
        saw_mixing = .false.
        open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
        if (ios /= 0) call parse_error(filename, 0, 'cannot open force-field file')
        line_number = 0
        do
            call read_clean_line(unit, line, line_number, ios)
            if (ios < 0) exit
            if (ios > 0) call parse_error(filename, line_number, 'cannot read force-field line')
            if (len_trim(line) == 0) cycle
            read(line, *, iostat=ios) keyword
            if (ios /= 0) call parse_error(filename, line_number, 'cannot read force-field keyword')
            keyword = lowercase(trim(keyword))
            select case (trim(keyword))
            case ('force_field')
                read(line, *, iostat=ios) keyword, version
                if (ios /= 0 .or. version /= 1) then
                    call parse_error(filename, line_number, 'unsupported force-field version')
                end if
                saw_header = .true.
            case ('units')
                read(line, *, iostat=ios) keyword, value
                if (ios /= 0) call parse_error(filename, line_number, 'unit system is missing')
                self%unit_system = lowercase(trim(value))
                if (trim(self%unit_system) /= 'reduced' .and. &
                        trim(self%unit_system) /= 'nm-ps-kjmol') then
                    call parse_error(filename, line_number, 'units must be reduced or nm-ps-kjmol')
                end if
                saw_units = .true.
            case ('cutoff')
                read(line, *, iostat=ios) keyword, self%cutoff_value
                if (ios /= 0 .or. self%cutoff_value <= 0.0_dp) then
                    call parse_error(filename, line_number, 'cutoff must be positive')
                end if
                saw_cutoff = .true.
            case ('mixing')
                read(line, *, iostat=ios) keyword, value
                if (ios /= 0) call parse_error(filename, line_number, 'mixing rule is missing')
                self%mixing_rule = lowercase(trim(value))
                if (trim(self%mixing_rule) /= 'lorentz-berthelot') then
                    call parse_error(filename, line_number, 'only lorentz-berthelot mixing is supported')
                end if
                saw_mixing = .true.
            case ('atom_type')
                counts(1) = counts(1) + 1
            case ('bond_type')
                counts(2) = counts(2) + 1
            case ('angle_type')
                counts(3) = counts(3) + 1
            case ('proper_type')
                counts(4) = counts(4) + 1
            case ('improper_type')
                counts(5) = counts(5) + 1
            case default
                call parse_error(filename, line_number, 'unknown force-field keyword: '//trim(keyword))
            end select
        end do
        close(unit)
        if (.not. saw_header) call parse_error(filename, 0, 'force_field 1 header is missing')
        if (.not. saw_units) call parse_error(filename, 0, 'units record is missing')
        if (.not. saw_cutoff) call parse_error(filename, 0, 'cutoff record is missing')
        if (.not. saw_mixing) call parse_error(filename, 0, 'mixing record is missing')
        if (counts(1) < 1) call parse_error(filename, 0, 'at least one atom_type record is required')
    end subroutine scan_force_field

    subroutine read_atom_types(self, filename)
        class(force_field), intent(inout) :: self
        character(len=*),   intent(in)    :: filename
        character(len=512)                :: line
        character(len=64)                 :: keyword
        character(len=type_name_length)   :: atom_name
        real(dp)                          :: atom_mass, epsilon_lj, sigma_lj
        integer                           :: unit, ios, line_number, i, previous

        open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
        if (ios /= 0) call parse_error(filename, 0, 'cannot reopen force-field file')
        line_number = 0
        i = 0
        do
            call read_clean_line(unit, line, line_number, ios)
            if (ios < 0) exit
            if (ios > 0) call parse_error(filename, line_number, 'cannot read force-field line')
            if (len_trim(line) == 0) cycle
            read(line, *, iostat=ios) keyword
            if (ios /= 0) call parse_error(filename, line_number, 'cannot read force-field keyword')
            if (lowercase(trim(keyword)) /= 'atom_type') cycle
            read(line, *, iostat=ios) keyword, atom_name, atom_mass, epsilon_lj, sigma_lj
            if (ios /= 0) then
                call parse_error(filename, line_number, &
                    'atom_type needs name, mass, epsilon, and sigma')
            end if
            if (atom_mass <= 0.0_dp .or. epsilon_lj <= 0.0_dp .or. sigma_lj <= 0.0_dp) then
                call parse_error(filename, line_number, &
                    'atom_type mass, epsilon, and sigma must be positive')
            end if
            do previous = 1, i
                if (lowercase(trim(self%atom_types(previous)%name)) == &
                        lowercase(trim(atom_name))) then
                    call parse_error(filename, line_number, 'duplicate atom type: '//trim(atom_name))
                end if
            end do
            i = i + 1
            self%atom_types(i)%name = trim(atom_name)
            self%atom_types(i)%mass = atom_mass
            self%atom_types(i)%epsilon_lj = epsilon_lj
            self%atom_types(i)%sigma_lj = sigma_lj
        end do
        close(unit)
    end subroutine read_atom_types

    subroutine read_bonded_types(self, filename)
        class(force_field), intent(inout) :: self
        character(len=*),   intent(in)    :: filename
        character(len=512)                :: line
        character(len=64)                 :: keyword
        character(len=type_name_length)   :: names(4)
        real(dp)                          :: equilibrium, force_constant, phase_degrees
        integer                           :: unit, ios, line_number, indices(4), periodicity
        integer                           :: nbond, nangle, nproper, nimproper

        open(newunit=unit, file=filename, status='old', action='read', iostat=ios)
        if (ios /= 0) call parse_error(filename, 0, 'cannot reopen force-field file')
        line_number = 0
        nbond = 0
        nangle = 0
        nproper = 0
        nimproper = 0
        do
            call read_clean_line(unit, line, line_number, ios)
            if (ios < 0) exit
            if (ios > 0) call parse_error(filename, line_number, 'cannot read force-field line')
            if (len_trim(line) == 0) cycle
            read(line, *, iostat=ios) keyword
            if (ios /= 0) call parse_error(filename, line_number, 'cannot read force-field keyword')
            select case (lowercase(trim(keyword)))
            case ('bond_type')
                read(line, *, iostat=ios) keyword, names(1:2), equilibrium, force_constant
                if (ios /= 0) call parse_error(filename, line_number, 'invalid bond_type record')
                call resolve_types(self, filename, line_number, names(1:2), indices(1:2))
                if (equilibrium <= 0.0_dp .or. force_constant < 0.0_dp) then
                    call parse_error(filename, line_number, 'invalid bond_type values')
                end if
                if (find_bond_record(self, indices(1), indices(2)) /= 0) then
                    call parse_error(filename, line_number, 'duplicate bond_type record')
                end if
                nbond = nbond + 1
                self%bond_types(nbond)%types = indices(1:2)
                self%bond_types(nbond)%equilibrium = equilibrium
                self%bond_types(nbond)%force_constant = force_constant
            case ('angle_type')
                read(line, *, iostat=ios) keyword, names(1:3), equilibrium, force_constant
                if (ios /= 0) call parse_error(filename, line_number, 'invalid angle_type record')
                call resolve_types(self, filename, line_number, names(1:3), indices(1:3))
                if (equilibrium <= 0.0_dp .or. equilibrium >= 180.0_dp .or. &
                        force_constant < 0.0_dp) then
                    call parse_error(filename, line_number, 'invalid angle_type values')
                end if
                if (find_angle_record(self, indices(1:3)) /= 0) then
                    call parse_error(filename, line_number, 'duplicate angle_type record')
                end if
                nangle = nangle + 1
                self%angle_types(nangle)%types = indices(1:3)
                self%angle_types(nangle)%equilibrium = equilibrium * degrees_to_radians
                self%angle_types(nangle)%force_constant = force_constant
            case ('proper_type')
                read(line, *, iostat=ios) keyword, names, periodicity, phase_degrees, force_constant
                if (ios /= 0) call parse_error(filename, line_number, 'invalid proper_type record')
                call resolve_types(self, filename, line_number, names, indices)
                call validate_torsion(filename, line_number, periodicity, force_constant)
                nproper = nproper + 1
                self%proper_types(nproper)%types = indices
                self%proper_types(nproper)%periodicity = periodicity
                self%proper_types(nproper)%phase = phase_degrees * degrees_to_radians
                self%proper_types(nproper)%force_constant = force_constant
            case ('improper_type')
                read(line, *, iostat=ios) keyword, names, periodicity, phase_degrees, force_constant
                if (ios /= 0) call parse_error(filename, line_number, 'invalid improper_type record')
                call resolve_types(self, filename, line_number, names, indices)
                call validate_torsion(filename, line_number, periodicity, force_constant)
                nimproper = nimproper + 1
                self%improper_types(nimproper)%types = indices
                self%improper_types(nimproper)%periodicity = periodicity
                self%improper_types(nimproper)%phase = phase_degrees * degrees_to_radians
                self%improper_types(nimproper)%force_constant = force_constant
            end select
        end do
        close(unit)
    end subroutine read_bonded_types

    subroutine read_clean_line(unit, line, line_number, ios)
        integer,          intent(in)    :: unit
        character(len=*), intent(out)   :: line
        integer,          intent(inout) :: line_number
        integer,          intent(out)   :: ios
        integer                       :: comment_at

        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) return
        line_number = line_number + 1
        comment_at = index(line, '#')
        if (comment_at > 0) line(comment_at:) = ' '
    end subroutine read_clean_line

    subroutine resolve_types(self, filename, line_number, names, indices)
        class(force_field), intent(in)  :: self
        character(len=*),   intent(in)  :: filename
        integer,            intent(in)  :: line_number
        character(len=*),   intent(in)  :: names(:)
        integer,            intent(out) :: indices(:)
        integer                        :: i

        do i = 1, size(names)
            indices(i) = lookup_type_index(self, names(i))
            if (indices(i) == 0) then
                call parse_error(filename, line_number, 'unknown atom type: '//trim(names(i)))
            end if
        end do
    end subroutine resolve_types

    subroutine validate_torsion(filename, line_number, periodicity, force_constant)
        character(len=*), intent(in) :: filename
        integer,          intent(in) :: line_number, periodicity
        real(dp),         intent(in) :: force_constant

        if (periodicity < 1 .or. force_constant < 0.0_dp) then
            call parse_error(filename, line_number, 'invalid torsion values')
        end if
    end subroutine validate_torsion

    integer function force_field_type_index(self, name)
        class(force_field), intent(in) :: self
        character(len=*),   intent(in) :: name

        if (.not. self%is_constructed) then
            force_field_type_index = 0
        else
            force_field_type_index = lookup_type_index(self, name)
        end if
    end function force_field_type_index

    integer function lookup_type_index(self, name)
        class(force_field), intent(in) :: self
        character(len=*),   intent(in) :: name
        integer                        :: i

        lookup_type_index = 0
        do i = 1, size(self%atom_types)
            if (lowercase(trim(self%atom_types(i)%name)) == lowercase(trim(name))) then
                lookup_type_index = i
                return
            end if
        end do
    end function lookup_type_index

    integer function force_field_type_count(self)
        class(force_field), intent(in) :: self
        force_field_type_count = allocated_size(self%atom_types)
    end function force_field_type_count

    integer function force_field_bond_parameter_count(self)
        class(force_field), intent(in) :: self
        force_field_bond_parameter_count = allocated_size_bond(self%bond_types)
    end function force_field_bond_parameter_count

    integer function force_field_angle_parameter_count(self)
        class(force_field), intent(in) :: self
        force_field_angle_parameter_count = allocated_size_angle(self%angle_types)
    end function force_field_angle_parameter_count

    integer function force_field_proper_parameter_count(self)
        class(force_field), intent(in) :: self
        force_field_proper_parameter_count = allocated_size_torsion(self%proper_types)
    end function force_field_proper_parameter_count

    integer function force_field_improper_parameter_count(self)
        class(force_field), intent(in) :: self
        force_field_improper_parameter_count = allocated_size_torsion(self%improper_types)
    end function force_field_improper_parameter_count

    integer function allocated_size(values)
        type(atom_type_parameters), allocatable, intent(in) :: values(:)
        allocated_size = 0
        if (allocated(values)) allocated_size = size(values)
    end function allocated_size

    integer function allocated_size_bond(values)
        type(bond_type_parameters), allocatable, intent(in) :: values(:)
        allocated_size_bond = 0
        if (allocated(values)) allocated_size_bond = size(values)
    end function allocated_size_bond

    integer function allocated_size_angle(values)
        type(angle_type_parameters), allocatable, intent(in) :: values(:)
        allocated_size_angle = 0
        if (allocated(values)) allocated_size_angle = size(values)
    end function allocated_size_angle

    integer function allocated_size_torsion(values)
        type(torsion_type_parameters), allocatable, intent(in) :: values(:)
        allocated_size_torsion = 0
        if (allocated(values)) allocated_size_torsion = size(values)
    end function allocated_size_torsion

    real(dp) function force_field_mass(self, type_id)
        class(force_field), intent(in) :: self
        integer,            intent(in) :: type_id
        call require_type(self, type_id)
        force_field_mass = self%atom_types(type_id)%mass
    end function force_field_mass

    real(dp) function force_field_cutoff(self)
        class(force_field), intent(in) :: self
        if (.not. self%is_constructed) error stop 'force field is not loaded'
        force_field_cutoff = self%cutoff_value
    end function force_field_cutoff

    function force_field_units(self) result(value)
        class(force_field), intent(in) :: self
        character(len=label_length)    :: value
        if (.not. self%is_constructed) error stop 'force field is not loaded'
        value = self%unit_system
    end function force_field_units

    real(dp) function force_field_boltzmann_constant(self)
        class(force_field), intent(in) :: self
        if (.not. self%is_constructed) error stop 'force field is not loaded'
        select case (trim(self%unit_system))
        case ('reduced')
            force_field_boltzmann_constant = 1.0_dp
        case ('nm-ps-kjmol')
            force_field_boltzmann_constant = 0.00831446261815324_dp
        case default
            error stop 'force field has an unsupported unit system'
        end select
    end function force_field_boltzmann_constant

    real(dp) function force_field_coulomb_constant(self)
        class(force_field), intent(in) :: self
        if (.not. self%is_constructed) error stop 'force field is not loaded'
        select case (trim(self%unit_system))
        case ('reduced')
            force_field_coulomb_constant = 1.0_dp
        case ('nm-ps-kjmol')
            force_field_coulomb_constant = 138.93545764438198_dp
        case default
            error stop 'force field has an unsupported unit system'
        end select
    end function force_field_coulomb_constant

    real(dp) function force_field_pressure_conversion(self)
        class(force_field), intent(in) :: self
        if (.not. self%is_constructed) error stop 'force field is not loaded'
        select case (trim(self%unit_system))
        case ('reduced')
            force_field_pressure_conversion = 1.0_dp
        case ('nm-ps-kjmol')
            force_field_pressure_conversion = 16.605390671738468_dp
        case default
            error stop 'force field has an unsupported unit system'
        end select
    end function force_field_pressure_conversion

    function force_field_pressure_units(self) result(value)
        class(force_field), intent(in) :: self
        character(len=label_length)    :: value
        if (.not. self%is_constructed) error stop 'force field is not loaded'
        select case (trim(self%unit_system))
        case ('reduced')
            value = 'reduced'
        case ('nm-ps-kjmol')
            value = 'bar'
        case default
            error stop 'force field has an unsupported unit system'
        end select
    end function force_field_pressure_units

    subroutine force_field_pair_parameters(self, first_type, second_type, epsilon_lj, sigma_lj)
        class(force_field), intent(in)  :: self
        integer,            intent(in)  :: first_type, second_type
        real(dp),           intent(out) :: epsilon_lj, sigma_lj
        call require_type(self, first_type)
        call require_type(self, second_type)
        epsilon_lj = sqrt(self%atom_types(first_type)%epsilon_lj * &
            self%atom_types(second_type)%epsilon_lj)
        sigma_lj = 0.5_dp * (self%atom_types(first_type)%sigma_lj + &
            self%atom_types(second_type)%sigma_lj)
    end subroutine force_field_pair_parameters

    subroutine force_field_bond_parameters(self, first_type, second_type, equilibrium, force_constant)
        class(force_field), intent(in)  :: self
        integer,            intent(in)  :: first_type, second_type
        real(dp),           intent(out) :: equilibrium, force_constant
        integer                        :: record

        record = find_bond_record(self, first_type, second_type)
        if (record == 0) error stop 'missing bond_type parameters'
        equilibrium = self%bond_types(record)%equilibrium
        force_constant = self%bond_types(record)%force_constant
    end subroutine force_field_bond_parameters

    subroutine force_field_angle_parameters(self, types, equilibrium, force_constant)
        class(force_field), intent(in)  :: self
        integer,            intent(in)  :: types(3)
        real(dp),           intent(out) :: equilibrium, force_constant
        integer                        :: record

        record = find_angle_record(self, types)
        if (record == 0) error stop 'missing angle_type parameters'
        equilibrium = self%angle_types(record)%equilibrium
        force_constant = self%angle_types(record)%force_constant
    end subroutine force_field_angle_parameters

    integer function find_bond_record(self, first_type, second_type)
        class(force_field), intent(in) :: self
        integer,            intent(in) :: first_type, second_type
        integer                        :: i

        find_bond_record = 0
        do i = 1, size(self%bond_types)
            if (all(self%bond_types(i)%types == [first_type, second_type]) .or. &
                    all(self%bond_types(i)%types == [second_type, first_type])) then
                find_bond_record = i
                return
            end if
        end do
    end function find_bond_record

    integer function find_angle_record(self, types)
        class(force_field), intent(in) :: self
        integer,            intent(in) :: types(3)
        integer                        :: i

        find_angle_record = 0
        do i = 1, size(self%angle_types)
            if (all(self%angle_types(i)%types == types) .or. &
                    all(self%angle_types(i)%types == types(3:1:-1))) then
                find_angle_record = i
                return
            end if
        end do
    end function find_angle_record

    integer function force_field_proper_term_count(self, types)
        class(force_field), intent(in) :: self
        integer,            intent(in) :: types(4)
        force_field_proper_term_count = matching_torsion_count(self%proper_types, types)
    end function force_field_proper_term_count

    integer function force_field_improper_term_count(self, types)
        class(force_field), intent(in) :: self
        integer,            intent(in) :: types(4)
        force_field_improper_term_count = matching_torsion_count(self%improper_types, types)
    end function force_field_improper_term_count

    integer function matching_torsion_count(records, types)
        type(torsion_type_parameters), intent(in) :: records(:)
        integer,                       intent(in) :: types(4)
        integer                                   :: i

        matching_torsion_count = 0
        do i = 1, size(records)
            if (torsion_matches(records(i)%types, types)) then
                matching_torsion_count = matching_torsion_count + 1
            end if
        end do
    end function matching_torsion_count

    subroutine force_field_proper_parameters(self, types, occurrence, periodicity, phase, force_constant)
        class(force_field), intent(in)  :: self
        integer,            intent(in)  :: types(4), occurrence
        integer,            intent(out) :: periodicity
        real(dp),           intent(out) :: phase, force_constant
        call get_torsion_parameters(self%proper_types, types, occurrence, periodicity, phase, force_constant)
    end subroutine force_field_proper_parameters

    subroutine force_field_improper_parameters(self, types, occurrence, periodicity, phase, force_constant)
        class(force_field), intent(in)  :: self
        integer,            intent(in)  :: types(4), occurrence
        integer,            intent(out) :: periodicity
        real(dp),           intent(out) :: phase, force_constant
        call get_torsion_parameters(self%improper_types, types, occurrence, periodicity, phase, force_constant)
    end subroutine force_field_improper_parameters

    subroutine get_torsion_parameters(records, types, occurrence, periodicity, phase, force_constant)
        type(torsion_type_parameters), intent(in)  :: records(:)
        integer,                       intent(in)  :: types(4), occurrence
        integer,                       intent(out) :: periodicity
        real(dp),                      intent(out) :: phase, force_constant
        integer                                   :: i, matched

        if (occurrence < 1) error stop 'torsion term occurrence must be positive'
        matched = 0
        do i = 1, size(records)
            if (torsion_matches(records(i)%types, types)) then
                matched = matched + 1
                if (matched == occurrence) then
                    periodicity = records(i)%periodicity
                    phase = records(i)%phase
                    force_constant = records(i)%force_constant
                    return
                end if
            end if
        end do
        error stop 'torsion term occurrence is out of range'
    end subroutine get_torsion_parameters

    logical function torsion_matches(record_types, requested_types)
        integer, intent(in) :: record_types(4), requested_types(4)
        torsion_matches = all(record_types == requested_types) .or. &
            all(record_types == requested_types(4:1:-1))
    end function torsion_matches

    logical function force_field_loaded(self)
        class(force_field), intent(in) :: self
        force_field_loaded = self%is_constructed
    end function force_field_loaded

    subroutine require_type(self, type_id)
        class(force_field), intent(in) :: self
        integer,            intent(in) :: type_id
        if (.not. self%is_constructed) error stop 'force field is not loaded'
        if (type_id < 1 .or. type_id > size(self%atom_types)) then
            error stop 'force-field type index is out of range'
        end if
    end subroutine require_type

    subroutine force_field_kill(self)
        class(force_field), intent(inout) :: self

        if (allocated(self%atom_types)) deallocate(self%atom_types)
        if (allocated(self%bond_types)) deallocate(self%bond_types)
        if (allocated(self%angle_types)) deallocate(self%angle_types)
        if (allocated(self%proper_types)) deallocate(self%proper_types)
        if (allocated(self%improper_types)) deallocate(self%improper_types)
        self%cutoff_value = 0.0_dp
        self%mixing_rule = ''
        self%unit_system = ''
        self%is_constructed = .false.
    end subroutine force_field_kill

    subroutine force_field_finalize(self)
        type(force_field), intent(inout) :: self
        call self%kill()
    end subroutine force_field_finalize

    subroutine parse_error(filename, line_number, message)
        character(len=*), intent(in) :: filename, message
        integer,          intent(in) :: line_number

        if (line_number > 0) then
            write(error_unit, '(A,A,A,I0,A,A)') 'Force-field error in ', trim(filename), &
                ':', line_number, ': ', trim(message)
        else
            write(error_unit, '(A,A,A,A)') 'Force-field error in ', trim(filename), ': ', trim(message)
        end if
        error stop 1
    end subroutine parse_error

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

end module md_force_field_module
