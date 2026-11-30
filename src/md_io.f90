module md_io_module
    use, intrinsic :: iso_fortran_env, only: error_unit
    use md_kinds,                      only: dp
    use md_system_module,              only: md_observables, md_system
    implicit none
    private

    integer, parameter :: token_length = 64

    public :: md_trajectory_frame, md_trajectory_reader, md_trajectory_writer
    public :: read_checkpoint, write_checkpoint

    type :: md_trajectory_frame
        integer               :: step              = 0
        real(dp)              :: time              = 0.0_dp
        real(dp)              :: box_vectors(3, 3) = 0.0_dp
        real(dp), allocatable :: positions(:,:)
        real(dp), allocatable :: velocities(:,:)
        type(md_observables)  :: observables
    contains
        procedure :: kill => trajectory_frame_kill
    end type md_trajectory_frame

    type :: md_trajectory_writer
        private
        integer :: unit    = 0
        logical :: is_open = .false.
    contains
        procedure :: open        => trajectory_writer_open
        procedure :: write_frame => trajectory_writer_write_frame
        procedure :: close       => trajectory_writer_close
        final :: trajectory_writer_finalize
    end type md_trajectory_writer

    type :: md_trajectory_reader
        private
        integer :: unit    = 0
        logical :: is_open = .false.
    contains
        procedure :: open      => trajectory_reader_open
        procedure :: read_next => trajectory_reader_read_next
        procedure :: close     => trajectory_reader_close
        final :: trajectory_reader_finalize
    end type md_trajectory_reader

contains

    subroutine trajectory_writer_open(self, filename)
        class(md_trajectory_writer), intent(inout) :: self
        character(len=*),            intent(in)    :: filename
        integer                                    :: ios

        call self%close()
        open(newunit=self%unit, file=filename, status='replace', action='write', &
            form='formatted', iostat=ios)
        if (ios /= 0) call io_error(filename, 'cannot open trajectory for writing')
        write(self%unit, '(A)') 'molecular_dynamics_trajectory 1'
        self%is_open = .true.
    end subroutine trajectory_writer_open

    subroutine trajectory_writer_write_frame(self, system, step, time, observables)
        class(md_trajectory_writer), intent(inout) :: self
        type(md_system),             intent(in)    :: system
        integer,                     intent(in)    :: step
        real(dp),                    intent(in)    :: time
        type(md_observables),        intent(in)    :: observables
        real(dp), allocatable                      :: positions(:,:), velocities(:,:), forces(:,:), masses(:)
        real(dp)                                   :: boltzmann_constant, box_vectors(3, 3)
        integer                                    :: atom, row, n

        if (.not. self%is_open) error stop 'trajectory writer is not open'
        if (step < 0 .or. time < 0.0_dp) error stop 'trajectory step and time must be non-negative'
        n = system%size()
        allocate(positions(3, n), velocities(3, n), forces(3, n), masses(n))
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        call system%box_vectors(box_vectors)

        write(self%unit, '(A,1X,I0,1X,ES26.17E3,1X,I0)') 'frame', step, time, n
        write(self%unit, '(A)') 'box'
        do row = 1, 3
            write(self%unit, '(3(ES26.17E3,1X))') box_vectors(row, :)
        end do
        write(self%unit, '(A,11(1X,ES26.17E3))') 'thermo', observables%kinetic_energy, &
            observables%lennard_jones_energy, observables%coulomb_energy, &
            observables%bond_energy, observables%angle_energy, observables%proper_energy, &
            observables%improper_energy, observables%potential_energy, &
            observables%total_energy, observables%temperature, observables%pressure
        write(self%unit, '(A,1X,A,1X,L1)') 'pressure', trim(observables%pressure_units), &
            observables%pressure_is_complete
        write(self%unit, '(A,1X,ES26.17E3)') 'volume', observables%volume
        write(self%unit, '(A,3(1X,ES26.17E3))') 'momentum', observables%momentum
        call write_tensor(self%unit, 'kinetic_tensor', observables%kinetic_tensor)
        call write_tensor(self%unit, 'virial_tensor', observables%virial_tensor)
        call write_tensor(self%unit, 'pressure_tensor', observables%pressure_tensor)
        write(self%unit, '(A)') 'atoms'
        do atom = 1, n
            write(self%unit, '(I0,1X,6(ES26.17E3,1X))') atom, positions(:, atom), velocities(:, atom)
        end do
        write(self%unit, '(A)') 'end_frame'
        flush(self%unit)
    end subroutine trajectory_writer_write_frame

    subroutine trajectory_writer_close(self)
        class(md_trajectory_writer), intent(inout) :: self
        if (self%is_open) close(self%unit)
        self%unit = 0
        self%is_open = .false.
    end subroutine trajectory_writer_close

    subroutine trajectory_writer_finalize(self)
        type(md_trajectory_writer), intent(inout) :: self
        call self%close()
    end subroutine trajectory_writer_finalize

    subroutine trajectory_reader_open(self, filename)
        class(md_trajectory_reader), intent(inout) :: self
        character(len=*),            intent(in)    :: filename
        character(len=token_length)                :: label
        integer                                    :: ios, version

        call self%close()
        open(newunit=self%unit, file=filename, status='old', action='read', &
            form='formatted', iostat=ios)
        if (ios /= 0) call io_error(filename, 'cannot open trajectory for reading')
        read(self%unit, *, iostat=ios) label, version
        if (ios /= 0 .or. trim(label) /= 'molecular_dynamics_trajectory' .or. version /= 1) then
            call io_error(filename, 'unsupported trajectory header')
        end if
        self%is_open = .true.
    end subroutine trajectory_reader_open

    subroutine trajectory_reader_read_next(self, frame, has_frame)
        class(md_trajectory_reader), intent(inout) :: self
        type(md_trajectory_frame),   intent(inout) :: frame
        logical,                     intent(out)   :: has_frame
        character(len=token_length)                :: label, pressure_units
        integer                                    :: ios, atom, atom_index, row, n

        if (.not. self%is_open) error stop 'trajectory reader is not open'
        call frame%kill()
        read(self%unit, *, iostat=ios) label, frame%step, frame%time, n
        if (ios < 0) then
            has_frame = .false.
            return
        end if
        if (ios /= 0 .or. trim(label) /= 'frame' .or. n < 1) then
            error stop 'invalid trajectory frame header'
        end if
        read(self%unit, *, iostat=ios) label
        if (ios /= 0 .or. trim(label) /= 'box') error stop 'trajectory box record is missing'
        do row = 1, 3
            read(self%unit, *, iostat=ios) frame%box_vectors(row, :)
            if (ios /= 0) error stop 'invalid trajectory box vectors'
        end do
        read(self%unit, *, iostat=ios) label, frame%observables%kinetic_energy, &
            frame%observables%lennard_jones_energy, frame%observables%coulomb_energy, &
            frame%observables%bond_energy, frame%observables%angle_energy, &
            frame%observables%proper_energy, frame%observables%improper_energy, &
            frame%observables%potential_energy, frame%observables%total_energy, &
            frame%observables%temperature, frame%observables%pressure
        if (ios /= 0 .or. trim(label) /= 'thermo') error stop 'invalid trajectory thermo record'
        read(self%unit, *, iostat=ios) label, pressure_units, frame%observables%pressure_is_complete
        if (ios /= 0 .or. trim(label) /= 'pressure') error stop 'invalid trajectory pressure record'
        frame%observables%pressure_units = trim(pressure_units)
        read(self%unit, *, iostat=ios) label, frame%observables%volume
        if (ios /= 0 .or. trim(label) /= 'volume') error stop 'invalid trajectory volume record'
        read(self%unit, *, iostat=ios) label, frame%observables%momentum
        if (ios /= 0 .or. trim(label) /= 'momentum') error stop 'invalid trajectory momentum record'
        call read_tensor(self%unit, 'kinetic_tensor', frame%observables%kinetic_tensor)
        call read_tensor(self%unit, 'virial_tensor', frame%observables%virial_tensor)
        call read_tensor(self%unit, 'pressure_tensor', frame%observables%pressure_tensor)
        read(self%unit, *, iostat=ios) label
        if (ios /= 0 .or. trim(label) /= 'atoms') error stop 'trajectory atoms record is missing'
        allocate(frame%positions(3, n), frame%velocities(3, n))
        do atom = 1, n
            read(self%unit, *, iostat=ios) atom_index, frame%positions(:, atom), &
                frame%velocities(:, atom)
            if (ios /= 0 .or. atom_index /= atom) error stop 'invalid trajectory atom record'
        end do
        read(self%unit, *, iostat=ios) label
        if (ios /= 0 .or. trim(label) /= 'end_frame') error stop 'trajectory frame terminator is missing'
        has_frame = .true.
    end subroutine trajectory_reader_read_next

    subroutine trajectory_reader_close(self)
        class(md_trajectory_reader), intent(inout) :: self
        if (self%is_open) close(self%unit)
        self%unit = 0
        self%is_open = .false.
    end subroutine trajectory_reader_close

    subroutine trajectory_reader_finalize(self)
        type(md_trajectory_reader), intent(inout) :: self
        call self%close()
    end subroutine trajectory_reader_finalize

    subroutine trajectory_frame_kill(self)
        class(md_trajectory_frame), intent(inout) :: self
        if (allocated(self%positions)) deallocate(self%positions)
        if (allocated(self%velocities)) deallocate(self%velocities)
        self%step = 0
        self%time = 0.0_dp
        self%box_vectors = 0.0_dp
        self%observables = md_observables()
    end subroutine trajectory_frame_kill

    subroutine write_tensor(unit, label, tensor)
        integer,          intent(in) :: unit
        character(len=*), intent(in) :: label
        real(dp),         intent(in) :: tensor(3, 3)
        integer                      :: row

        write(unit, '(A)') trim(label)
        do row = 1, 3
            write(unit, '(3(ES26.17E3,1X))') tensor(row, :)
        end do
    end subroutine write_tensor

    subroutine read_tensor(unit, expected_label, tensor)
        integer,          intent(in)  :: unit
        character(len=*), intent(in)  :: expected_label
        real(dp),         intent(out) :: tensor(3, 3)
        character(len=token_length)  :: label
        integer                      :: ios, row

        read(unit, *, iostat=ios) label
        if (ios /= 0 .or. trim(label) /= trim(expected_label)) then
            error stop 'trajectory tensor record is missing'
        end if
        do row = 1, 3
            read(unit, *, iostat=ios) tensor(row, :)
            if (ios /= 0) error stop 'invalid trajectory tensor record'
        end do
    end subroutine read_tensor

    subroutine write_checkpoint(filename, system, step, time, timestep)
        character(len=*), intent(in) :: filename
        type(md_system),  intent(in) :: system
        integer,          intent(in) :: step
        real(dp),         intent(in) :: time, timestep
        real(dp), allocatable        :: positions(:,:), velocities(:,:), forces(:,:), masses(:)
        real(dp)                     :: boltzmann_constant, box_vectors(3, 3)
        integer                      :: unit, ios, atom, row, n

        if (step < 0 .or. time < 0.0_dp .or. timestep <= 0.0_dp) then
            error stop 'checkpoint progress values are invalid'
        end if
        n = system%size()
        allocate(positions(3, n), velocities(3, n), forces(3, n), masses(n))
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        call system%box_vectors(box_vectors)
        open(newunit=unit, file=filename, status='replace', action='write', &
            form='formatted', iostat=ios)
        if (ios /= 0) call io_error(filename, 'cannot open checkpoint for writing')
        write(unit, '(A)') 'molecular_dynamics_checkpoint 1'
        write(unit, '(A,1X,I0)') 'atoms', n
        write(unit, '(A,1X,I0)') 'step', step
        write(unit, '(A,1X,ES26.17E3)') 'time', time
        write(unit, '(A,1X,ES26.17E3)') 'timestep', timestep
        write(unit, '(A)') 'box'
        do row = 1, 3
            write(unit, '(3(ES26.17E3,1X))') box_vectors(row, :)
        end do
        write(unit, '(A)') 'state'
        do atom = 1, n
            write(unit, '(I0,1X,6(ES26.17E3,1X))') atom, positions(:, atom), velocities(:, atom)
        end do
        write(unit, '(A)') 'end_checkpoint'
        close(unit)
    end subroutine write_checkpoint

    subroutine read_checkpoint(filename, positions, velocities, box_vectors, step, time, timestep)
        character(len=*), intent(in)               :: filename
        real(dp),         allocatable, intent(out) :: positions(:,:), velocities(:,:)
        real(dp),         intent(out)              :: box_vectors(3, 3), time, timestep
        integer,          intent(out)              :: step
        character(len=token_length)        :: label
        integer                            :: unit, ios, version, n, atom, atom_index, row

        open(newunit=unit, file=filename, status='old', action='read', &
            form='formatted', iostat=ios)
        if (ios /= 0) call io_error(filename, 'cannot open checkpoint for reading')
        read(unit, *, iostat=ios) label, version
        if (ios /= 0 .or. trim(label) /= 'molecular_dynamics_checkpoint' .or. version /= 1) then
            call io_error(filename, 'unsupported checkpoint header')
        end if
        read(unit, *, iostat=ios) label, n
        if (ios /= 0 .or. trim(label) /= 'atoms' .or. n < 1) error stop 'invalid checkpoint atom count'
        read(unit, *, iostat=ios) label, step
        if (ios /= 0 .or. trim(label) /= 'step' .or. step < 0) error stop 'invalid checkpoint step'
        read(unit, *, iostat=ios) label, time
        if (ios /= 0 .or. trim(label) /= 'time' .or. time < 0.0_dp) error stop 'invalid checkpoint time'
        read(unit, *, iostat=ios) label, timestep
        if (ios /= 0 .or. trim(label) /= 'timestep' .or. timestep <= 0.0_dp) then
            error stop 'invalid checkpoint timestep'
        end if
        read(unit, *, iostat=ios) label
        if (ios /= 0 .or. trim(label) /= 'box') error stop 'checkpoint box record is missing'
        do row = 1, 3
            read(unit, *, iostat=ios) box_vectors(row, :)
            if (ios /= 0) error stop 'invalid checkpoint box vectors'
        end do
        read(unit, *, iostat=ios) label
        if (ios /= 0 .or. trim(label) /= 'state') error stop 'checkpoint state record is missing'
        allocate(positions(3, n), velocities(3, n))
        do atom = 1, n
            read(unit, *, iostat=ios) atom_index, positions(:, atom), velocities(:, atom)
            if (ios /= 0 .or. atom_index /= atom) error stop 'invalid checkpoint atom record'
        end do
        read(unit, *, iostat=ios) label
        if (ios /= 0 .or. trim(label) /= 'end_checkpoint') then
            error stop 'checkpoint terminator is missing'
        end if
        close(unit)
    end subroutine read_checkpoint

    subroutine io_error(filename, message)
        character(len=*), intent(in) :: filename, message
        write(error_unit, '(A,A,A,A)') 'I/O error for ', trim(filename), ': ', trim(message)
        error stop 1
    end subroutine io_error

end module md_io_module
