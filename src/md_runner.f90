module md_runner_module
    use, intrinsic :: iso_fortran_env, only: output_unit
    use md_kinds,                      only: dp
    use md_barostat_module,            only: md_barostat_statistics
    use md_driver_module,              only: md_driver
    use md_minimizer_module,           only: md_minimization_result
    use md_system_module,              only: md_observables
    implicit none
    private

    integer, parameter :: path_length   = 1024
    integer, parameter :: option_length = 32
    integer, parameter :: line_length   = 2048
    integer, parameter :: unset_integer = -huge(0)
    integer, parameter :: key_count     = 30

    public :: run_configuration

    type :: md_run_configuration
        private
        character(len=path_length)   :: coordinate_file           = ''
        character(len=path_length)   :: topology_file             = ''
        character(len=path_length)   :: force_field_file          = ''
        character(len=path_length)   :: trajectory_file           = ''
        character(len=path_length)   :: checkpoint_file           = ''
        character(len=option_length) :: ensemble                  = 'nve'
        character(len=option_length) :: velocity_initialization   = 'input'
        character(len=option_length) :: minimization              = 'none'
        character(len=option_length) :: electrostatics            = 'direct'
        character(len=option_length) :: pme_backend               = 'cpu'
        real(dp)                     :: timestep                  = 0.0_dp
        real(dp)                     :: neighbor_skin             = -1.0_dp
        real(dp)                     :: temperature               = -1.0_dp
        real(dp)                     :: force_tolerance           = 1.0e-6_dp
        real(dp)                     :: initial_step              = 0.01_dp
        real(dp)                     :: pme_alpha                 = 0.0_dp
        real(dp)                     :: friction                  = 1.0_dp
        real(dp)                     :: target_pressure           = 0.0_dp
        real(dp)                     :: maximum_log_volume_change = 0.01_dp
        real(dp)                     :: constraint_tolerance      = 1.0e-10_dp
        integer                      :: steps                     = 0
        integer                      :: sample_every              = 100
        integer                      :: velocity_seed             = unset_integer
        integer                      :: minimization_steps        = 1000
        integer                      :: pme_grid(3)               = 0
        integer                      :: langevin_seed             = unset_integer
        integer                      :: barostat_interval         = 25
        integer                      :: barostat_seed             = unset_integer
        integer                      :: constraint_iterations     = 100
        logical                      :: exact_temperature         = .false.
    contains
        procedure          :: new      => run_configuration_new
        procedure          :: kill     => run_configuration_kill
        procedure, private :: validate => run_configuration_validate
        final :: run_configuration_finalize
    end type md_run_configuration

contains

    subroutine run_configuration(filename)
        character(len=*), intent(in) :: filename
        type(md_run_configuration)   :: config
        type(md_driver)              :: driver
        type(md_observables)         :: initial_values, final_values
        type(md_minimization_result) :: minimization_result
        type(md_barostat_statistics) :: barostat_statistics

        call config%new(filename)
        call construct_driver(config, driver)

        if (trim(config%electrostatics) == 'pme') then
            call driver%enable_pme(config%pme_alpha, config%pme_grid, trim(config%pme_backend))
        end if
        if (trim(config%minimization) /= 'none') then
            call driver%minimize(trim(config%minimization), config%minimization_steps, &
                config%force_tolerance, config%initial_step, minimization_result)
            call write_minimization_summary(minimization_result)
        end if
        if (trim(config%velocity_initialization) == 'generate') then
            call driver%generate_velocities(config%temperature, config%velocity_seed, &
                config%exact_temperature)
        end if

        write(output_unit, '(A,A)') 'Configuration: ', trim(filename)
        write(output_unit, '(A,A)') 'Coordinates:   ', trim(config%coordinate_file)
        write(output_unit, '(A,A)') 'Topology:      ', trim(config%topology_file)
        write(output_unit, '(A,A)') 'Force field:   ', trim(config%force_field_file)
        write(output_unit, '(A,A)') 'Ensemble:      ', trim(config%ensemble)

        select case (trim(config%ensemble))
        case ('nve')
            call run_nve(config, driver, initial_values, final_values)
        case ('langevin')
            call run_langevin(config, driver, initial_values, final_values)
        case ('npt')
            call run_npt(config, driver, initial_values, final_values, barostat_statistics)
            write(output_unit, '(A,I0,A,I0,A,F8.4)') 'Barostat: ', &
                barostat_statistics%accepted_moves, ' accepted / ', &
                barostat_statistics%attempted_moves, ' attempted; fraction ', &
                barostat_statistics%acceptance_fraction
        case ('constrained')
            call run_constrained(config, driver, initial_values, final_values)
        end select

        if (len_trim(config%checkpoint_file) > 0) then
            call driver%write_checkpoint(trim(config%checkpoint_file))
            write(output_unit, '(A,A)') 'Checkpoint:    ', trim(config%checkpoint_file)
        end if
        write(output_unit, '(A,ES16.8)') 'Initial total energy: ', initial_values%total_energy
        write(output_unit, '(A,ES16.8)') 'Final total energy:   ', final_values%total_energy

        call driver%kill()
        call config%kill()
    end subroutine run_configuration

    subroutine construct_driver(config, driver)
        type(md_run_configuration), intent(in)    :: config
        type(md_driver),            intent(inout) :: driver

        if (config%neighbor_skin > 0.0_dp) then
            call driver%new_from_files(trim(config%coordinate_file), trim(config%topology_file), &
                trim(config%force_field_file), config%timestep, config%steps, &
                config%sample_every, config%neighbor_skin)
        else
            call driver%new_from_files(trim(config%coordinate_file), trim(config%topology_file), &
                trim(config%force_field_file), config%timestep, config%steps, &
                config%sample_every)
        end if
    end subroutine construct_driver

    subroutine run_nve(config, driver, initial_values, final_values)
        type(md_run_configuration), intent(in)    :: config
        type(md_driver),            intent(inout) :: driver
        type(md_observables),       intent(out)   :: initial_values, final_values

        if (len_trim(config%trajectory_file) > 0) then
            call driver%run(initial_values, final_values, output_unit, &
                trim(config%trajectory_file))
        else
            call driver%run(initial_values, final_values, output_unit)
        end if
    end subroutine run_nve

    subroutine run_langevin(config, driver, initial_values, final_values)
        type(md_run_configuration), intent(in)    :: config
        type(md_driver),            intent(inout) :: driver
        type(md_observables),       intent(out)   :: initial_values, final_values

        if (len_trim(config%trajectory_file) > 0) then
            call driver%run_langevin(config%temperature, config%friction, &
                config%langevin_seed, initial_values, final_values, output_unit, &
                trim(config%trajectory_file))
        else
            call driver%run_langevin(config%temperature, config%friction, &
                config%langevin_seed, initial_values, final_values, output_unit)
        end if
    end subroutine run_langevin

    subroutine run_npt(config, driver, initial_values, final_values, statistics)
        type(md_run_configuration),   intent(in)    :: config
        type(md_driver),              intent(inout) :: driver
        type(md_observables),         intent(out)   :: initial_values, final_values
        type(md_barostat_statistics), intent(out)   :: statistics

        if (len_trim(config%trajectory_file) > 0) then
            call driver%run_npt(config%temperature, config%friction, &
                config%target_pressure, config%barostat_interval, &
                config%maximum_log_volume_change, config%langevin_seed, &
                config%barostat_seed, initial_values, final_values, statistics, &
                output_unit, trim(config%trajectory_file))
        else
            call driver%run_npt(config%temperature, config%friction, &
                config%target_pressure, config%barostat_interval, &
                config%maximum_log_volume_change, config%langevin_seed, &
                config%barostat_seed, initial_values, final_values, statistics, output_unit)
        end if
    end subroutine run_npt

    subroutine run_constrained(config, driver, initial_values, final_values)
        type(md_run_configuration), intent(in)    :: config
        type(md_driver),            intent(inout) :: driver
        type(md_observables),       intent(out)   :: initial_values, final_values

        if (len_trim(config%trajectory_file) > 0) then
            call driver%run_constrained(config%constraint_tolerance, &
                config%constraint_iterations, initial_values, final_values, output_unit, &
                trim(config%trajectory_file))
        else
            call driver%run_constrained(config%constraint_tolerance, &
                config%constraint_iterations, initial_values, final_values, output_unit)
        end if
    end subroutine run_constrained

    subroutine write_minimization_summary(result)
        type(md_minimization_result), intent(in) :: result

        write(output_unit, '(A,A)') 'Minimization status: ', trim(result%status)
        write(output_unit, '(A,I0)') 'Minimization iterations: ', result%iterations
        write(output_unit, '(A,ES16.8)') 'Minimized energy: ', result%final_energy
        write(output_unit, '(A,ES16.8)') 'Maximum force: ', result%maximum_force
    end subroutine write_minimization_summary

    subroutine run_configuration_new(self, filename)
        class(md_run_configuration), intent(inout) :: self
        character(len=*),            intent(in)    :: filename
        character(len=line_length)                 :: line, key, value
        character(len=path_length)                 :: base_directory
        logical                                    :: seen(key_count), header_seen, end_seen
        integer                                    :: unit, ios, line_number, version

        call self%kill()
        seen = .false.
        header_seen = .false.
        end_seen = .false.
        line_number = 0

        open(newunit=unit, file=filename, status='old', action='read', &
            form='formatted', iostat=ios)
        if (ios /= 0) call configuration_error(filename, 0, 'cannot open run configuration')

        do
            read(unit, '(A)', iostat=ios) line
            if (ios < 0) exit
            line_number = line_number + 1
            if (ios > 0) call configuration_error(filename, line_number, 'cannot read record')
            call clean_line(line)
            if (len_trim(line) == 0) cycle

            if (.not. header_seen) then
                read(line, *, iostat=ios) key, version
                if (ios /= 0 .or. trim(key) /= 'molecular_dynamics_run' .or. version /= 1) then
                    call configuration_error(filename, line_number, &
                        'expected molecular_dynamics_run 1 header')
                end if
                header_seen = .true.
                cycle
            end if

            if (end_seen) then
                call configuration_error(filename, line_number, 'record follows end_run')
            end if
            if (trim(line) == 'end_run') then
                end_seen = .true.
                cycle
            end if

            call split_record(line, key, value)
            call read_configuration_record(self, filename, line_number, &
                lowercase(trim(key)), trim(value), seen)
        end do
        close(unit)

        if (.not. header_seen) call configuration_error(filename, 0, 'configuration is empty')
        if (.not. end_seen) call configuration_error(filename, line_number, 'missing end_run')

        base_directory = directory_name(filename)
        call resolve_path(base_directory, self%coordinate_file)
        call resolve_path(base_directory, self%topology_file)
        call resolve_path(base_directory, self%force_field_file)
        call resolve_path(base_directory, self%trajectory_file)
        call resolve_path(base_directory, self%checkpoint_file)
        call self%validate(filename)
    end subroutine run_configuration_new

    subroutine read_configuration_record(self, filename, line_number, key, value, seen)
        class(md_run_configuration), intent(inout) :: self
        character(len=*),            intent(in)    :: filename, key, value
        integer,                     intent(in)    :: line_number
        logical,                     intent(inout) :: seen(:)

        select case (key)
        case ('coordinates')
            call mark_seen(seen(1), filename, line_number, key)
            call read_path(value, self%coordinate_file, filename, line_number)
        case ('topology')
            call mark_seen(seen(2), filename, line_number, key)
            call read_path(value, self%topology_file, filename, line_number)
        case ('force_field')
            call mark_seen(seen(3), filename, line_number, key)
            call read_path(value, self%force_field_file, filename, line_number)
        case ('ensemble')
            call mark_seen(seen(4), filename, line_number, key)
            self%ensemble = lowercase(value)
        case ('timestep')
            call mark_seen(seen(5), filename, line_number, key)
            call read_real(value, self%timestep, filename, line_number, key)
        case ('steps')
            call mark_seen(seen(6), filename, line_number, key)
            call read_integer(value, self%steps, filename, line_number, key)
        case ('sample_every')
            call mark_seen(seen(7), filename, line_number, key)
            call read_integer(value, self%sample_every, filename, line_number, key)
        case ('neighbor_skin')
            call mark_seen(seen(8), filename, line_number, key)
            call read_real(value, self%neighbor_skin, filename, line_number, key)
            if (self%neighbor_skin <= 0.0_dp) then
                call configuration_error(filename, line_number, &
                    'neighbor_skin must be positive')
            end if
        case ('trajectory')
            call mark_seen(seen(9), filename, line_number, key)
            call read_path(value, self%trajectory_file, filename, line_number)
        case ('checkpoint')
            call mark_seen(seen(10), filename, line_number, key)
            call read_path(value, self%checkpoint_file, filename, line_number)
        case ('velocity_initialization')
            call mark_seen(seen(11), filename, line_number, key)
            self%velocity_initialization = lowercase(value)
        case ('temperature')
            call mark_seen(seen(12), filename, line_number, key)
            call read_real(value, self%temperature, filename, line_number, key)
        case ('velocity_seed')
            call mark_seen(seen(13), filename, line_number, key)
            call read_integer(value, self%velocity_seed, filename, line_number, key)
        case ('exact_temperature')
            call mark_seen(seen(14), filename, line_number, key)
            call read_logical(value, self%exact_temperature, filename, line_number, key)
        case ('minimization')
            call mark_seen(seen(15), filename, line_number, key)
            self%minimization = lowercase(value)
        case ('minimization_steps')
            call mark_seen(seen(16), filename, line_number, key)
            call read_integer(value, self%minimization_steps, filename, line_number, key)
        case ('force_tolerance')
            call mark_seen(seen(17), filename, line_number, key)
            call read_real(value, self%force_tolerance, filename, line_number, key)
        case ('initial_step')
            call mark_seen(seen(18), filename, line_number, key)
            call read_real(value, self%initial_step, filename, line_number, key)
        case ('electrostatics')
            call mark_seen(seen(19), filename, line_number, key)
            self%electrostatics = lowercase(value)
        case ('pme_alpha')
            call mark_seen(seen(20), filename, line_number, key)
            call read_real(value, self%pme_alpha, filename, line_number, key)
        case ('pme_grid')
            call mark_seen(seen(21), filename, line_number, key)
            call read_integer_vector(value, self%pme_grid, filename, line_number, key)
        case ('pme_backend')
            call mark_seen(seen(22), filename, line_number, key)
            self%pme_backend = lowercase(value)
        case ('friction')
            call mark_seen(seen(23), filename, line_number, key)
            call read_real(value, self%friction, filename, line_number, key)
        case ('langevin_seed')
            call mark_seen(seen(24), filename, line_number, key)
            call read_integer(value, self%langevin_seed, filename, line_number, key)
        case ('target_pressure')
            call mark_seen(seen(25), filename, line_number, key)
            call read_real(value, self%target_pressure, filename, line_number, key)
        case ('barostat_interval')
            call mark_seen(seen(26), filename, line_number, key)
            call read_integer(value, self%barostat_interval, filename, line_number, key)
        case ('maximum_log_volume_change')
            call mark_seen(seen(27), filename, line_number, key)
            call read_real(value, self%maximum_log_volume_change, filename, line_number, key)
        case ('barostat_seed')
            call mark_seen(seen(28), filename, line_number, key)
            call read_integer(value, self%barostat_seed, filename, line_number, key)
        case ('constraint_tolerance')
            call mark_seen(seen(29), filename, line_number, key)
            call read_real(value, self%constraint_tolerance, filename, line_number, key)
        case ('constraint_iterations')
            call mark_seen(seen(30), filename, line_number, key)
            call read_integer(value, self%constraint_iterations, filename, line_number, key)
        case default
            call configuration_error(filename, line_number, 'unknown key: '//trim(key))
        end select
    end subroutine read_configuration_record

    subroutine run_configuration_validate(self, filename)
        class(md_run_configuration), intent(in) :: self
        character(len=*),            intent(in) :: filename
        logical                                 :: exists

        if (len_trim(self%coordinate_file) == 0) then
            call configuration_error(filename, 0, 'coordinates is required')
        end if
        if (len_trim(self%topology_file) == 0) then
            call configuration_error(filename, 0, 'topology is required')
        end if
        if (len_trim(self%force_field_file) == 0) then
            call configuration_error(filename, 0, 'force_field is required')
        end if
        if (self%timestep <= 0.0_dp) call configuration_error(filename, 0, 'timestep must be positive')
        if (self%steps < 1) call configuration_error(filename, 0, 'steps must be positive')
        if (self%sample_every < 1) then
            call configuration_error(filename, 0, 'sample_every must be positive')
        end if
        select case (trim(self%ensemble))
        case ('nve', 'langevin', 'npt', 'constrained')
        case default
            call configuration_error(filename, 0, &
                'ensemble must be nve, langevin, npt, or constrained')
        end select
        select case (trim(self%velocity_initialization))
        case ('input')
        case ('generate')
            if (self%temperature < 0.0_dp) then
                call configuration_error(filename, 0, &
                    'temperature is required for generated velocities')
            end if
            if (self%velocity_seed == unset_integer) then
                call configuration_error(filename, 0, &
                    'velocity_seed is required for generated velocities')
            end if
        case default
            call configuration_error(filename, 0, &
                'velocity_initialization must be input or generate')
        end select

        select case (trim(self%minimization))
        case ('none')
        case ('steepest-descent', 'sd', 'conjugate-gradient', 'cg')
            if (self%minimization_steps < 1) then
                call configuration_error(filename, 0, 'minimization_steps must be positive')
            end if
            if (self%force_tolerance <= 0.0_dp) then
                call configuration_error(filename, 0, 'force_tolerance must be positive')
            end if
            if (self%initial_step <= 0.0_dp) then
                call configuration_error(filename, 0, 'initial_step must be positive')
            end if
        case default
            call configuration_error(filename, 0, &
                'minimization must be none, steepest-descent, or conjugate-gradient')
        end select

        select case (trim(self%electrostatics))
        case ('direct')
        case ('pme')
            if (self%pme_alpha <= 0.0_dp) then
                call configuration_error(filename, 0, 'pme_alpha must be positive')
            end if
            if (any(self%pme_grid < 4)) then
                call configuration_error(filename, 0, 'each pme_grid dimension must be at least four')
            end if
        case default
            call configuration_error(filename, 0, 'electrostatics must be direct or pme')
        end select
        select case (trim(self%pme_backend))
        case ('cpu', 'mlx')
        case default
            call configuration_error(filename, 0, 'pme_backend must be cpu or mlx')
        end select

        if (trim(self%ensemble) == 'langevin' .or. trim(self%ensemble) == 'npt') then
            if (self%temperature < 0.0_dp) then
                call configuration_error(filename, 0, 'temperature is required for stochastic dynamics')
            end if
            if (self%friction <= 0.0_dp) then
                call configuration_error(filename, 0, 'friction must be positive')
            end if
            if (self%langevin_seed == unset_integer) then
                call configuration_error(filename, 0, 'langevin_seed is required')
            end if
        end if
        if (trim(self%ensemble) == 'npt') then
            if (self%temperature <= 0.0_dp) then
                call configuration_error(filename, 0, 'NPT temperature must be positive')
            end if
            if (self%barostat_interval < 1) then
                call configuration_error(filename, 0, 'barostat_interval must be positive')
            end if
            if (self%maximum_log_volume_change <= 0.0_dp) then
                call configuration_error(filename, 0, &
                    'maximum_log_volume_change must be positive')
            end if
            if (self%barostat_seed == unset_integer) then
                call configuration_error(filename, 0, 'barostat_seed is required')
            end if
        end if
        if (trim(self%ensemble) == 'constrained') then
            if (self%constraint_tolerance <= 0.0_dp) then
                call configuration_error(filename, 0, 'constraint_tolerance must be positive')
            end if
            if (self%constraint_iterations < 1) then
                call configuration_error(filename, 0, 'constraint_iterations must be positive')
            end if
        end if

        inquire(file=trim(self%coordinate_file), exist=exists)
        if (.not. exists) call configuration_error(filename, 0, 'coordinate file does not exist')
        inquire(file=trim(self%topology_file), exist=exists)
        if (.not. exists) call configuration_error(filename, 0, 'topology file does not exist')
        inquire(file=trim(self%force_field_file), exist=exists)
        if (.not. exists) call configuration_error(filename, 0, 'force-field file does not exist')
    end subroutine run_configuration_validate

    subroutine run_configuration_kill(self)
        class(md_run_configuration), intent(inout) :: self

        self%coordinate_file = ''
        self%topology_file = ''
        self%force_field_file = ''
        self%trajectory_file = ''
        self%checkpoint_file = ''
        self%ensemble = 'nve'
        self%velocity_initialization = 'input'
        self%minimization = 'none'
        self%electrostatics = 'direct'
        self%pme_backend = 'cpu'
        self%timestep = 0.0_dp
        self%neighbor_skin = -1.0_dp
        self%temperature = -1.0_dp
        self%force_tolerance = 1.0e-6_dp
        self%initial_step = 0.01_dp
        self%pme_alpha = 0.0_dp
        self%friction = 1.0_dp
        self%target_pressure = 0.0_dp
        self%maximum_log_volume_change = 0.01_dp
        self%constraint_tolerance = 1.0e-10_dp
        self%steps = 0
        self%sample_every = 100
        self%velocity_seed = unset_integer
        self%minimization_steps = 1000
        self%pme_grid = 0
        self%langevin_seed = unset_integer
        self%barostat_interval = 25
        self%barostat_seed = unset_integer
        self%constraint_iterations = 100
        self%exact_temperature = .false.
    end subroutine run_configuration_kill

    subroutine run_configuration_finalize(self)
        type(md_run_configuration), intent(inout) :: self

        call self%kill()
    end subroutine run_configuration_finalize

    subroutine clean_line(line)
        character(len=*), intent(inout) :: line
        integer                         :: comment

        comment = index(line, '#')
        if (comment > 0) line(comment:) = ' '
        line = adjustl(line)
    end subroutine clean_line

    subroutine split_record(line, key, value)
        character(len=*), intent(in)  :: line
        character(len=*), intent(out) :: key, value
        integer                       :: separator

        separator = scan(trim(line), ' '//achar(9))
        if (separator == 0) then
            key = trim(line)
            value = ''
        else
            key = trim(line(:separator - 1))
            value = adjustl(line(separator + 1:))
        end if
    end subroutine split_record

    subroutine mark_seen(was_seen, filename, line_number, key)
        logical,          intent(inout) :: was_seen
        character(len=*), intent(in)    :: filename, key
        integer,          intent(in)    :: line_number

        if (was_seen) call configuration_error(filename, line_number, 'duplicate key: '//trim(key))
        was_seen = .true.
    end subroutine mark_seen

    subroutine read_path(value, path, filename, line_number)
        character(len=*), intent(in)  :: value, filename
        character(len=*), intent(out) :: path
        integer,          intent(in)  :: line_number
        character(len=len(value))     :: normalized

        normalized = unquote(trim(value))
        if (len_trim(normalized) == 0) then
            call configuration_error(filename, line_number, 'path value is missing')
        end if
        if (lowercase(trim(normalized)) == 'none') then
            path = ''
        else
            path = trim(normalized)
        end if
    end subroutine read_path

    subroutine read_real(value, result, filename, line_number, key)
        character(len=*), intent(in)  :: value, filename, key
        real(dp),         intent(out) :: result
        integer,          intent(in)  :: line_number
        integer                       :: ios

        read(value, *, iostat=ios) result
        if (ios /= 0) call configuration_error(filename, line_number, &
            trim(key)//' requires one real value')
    end subroutine read_real

    subroutine read_integer(value, result, filename, line_number, key)
        character(len=*), intent(in)  :: value, filename, key
        integer,          intent(out) :: result
        integer,          intent(in)  :: line_number
        integer                       :: ios

        read(value, *, iostat=ios) result
        if (ios /= 0) call configuration_error(filename, line_number, &
            trim(key)//' requires one integer value')
    end subroutine read_integer

    subroutine read_integer_vector(value, result, filename, line_number, key)
        character(len=*), intent(in)  :: value, filename, key
        integer,          intent(out) :: result(3)
        integer,          intent(in)  :: line_number
        integer                       :: ios

        read(value, *, iostat=ios) result
        if (ios /= 0) call configuration_error(filename, line_number, &
            trim(key)//' requires three integer values')
    end subroutine read_integer_vector

    subroutine read_logical(value, result, filename, line_number, key)
        character(len=*), intent(in)  :: value, filename, key
        logical,          intent(out) :: result
        integer,          intent(in)  :: line_number

        select case (lowercase(trim(value)))
        case ('true', 't', 'yes', 'y', '1')
            result = .true.
        case ('false', 'f', 'no', 'n', '0')
            result = .false.
        case default
            call configuration_error(filename, line_number, &
                trim(key)//' requires a true or false value')
        end select
    end subroutine read_logical

    subroutine resolve_path(base_directory, path)
        character(len=*), intent(in)    :: base_directory
        character(len=*), intent(inout) :: path

        if (len_trim(path) == 0) return
        if (path(1:1) == '/') return
        if (trim(base_directory) == '.') return
        path = trim(base_directory)//'/'//trim(path)
    end subroutine resolve_path

    function directory_name(path) result(directory)
        character(len=*), intent(in) :: path
        character(len=path_length)   :: directory
        integer                      :: i

        directory = '.'
        do i = len_trim(path), 1, -1
            if (path(i:i) == '/') then
                if (i == 1) then
                    directory = '/'
                else
                    directory = path(:i - 1)
                end if
                return
            end if
        end do
    end function directory_name

    function unquote(value) result(result)
        character(len=*), intent(in) :: value
        character(len=len(value))    :: result
        integer                      :: n

        result = trim(value)
        n = len_trim(result)
        if (n >= 2) then
            if ((result(1:1) == '"' .and. result(n:n) == '"') .or. &
                    (result(1:1) == "'" .and. result(n:n) == "'")) then
                result = result(2:n - 1)
            end if
        end if
    end function unquote

    function lowercase(value) result(result)
        character(len=*), intent(in) :: value
        character(len=len(value))    :: result
        integer                      :: i, code

        result = value
        do i = 1, len(value)
            code = iachar(result(i:i))
            if (code >= iachar('A') .and. code <= iachar('Z')) then
                result(i:i) = achar(code + iachar('a') - iachar('A'))
            end if
        end do
    end function lowercase

    subroutine configuration_error(filename, line_number, detail)
        character(len=*), intent(in) :: filename, detail
        integer,          intent(in) :: line_number
        character(len=line_length)   :: message

        if (line_number > 0) then
            write(message, '(A,":",I0,": ",A)') trim(filename), line_number, trim(detail)
        else
            write(message, '(A,": ",A)') trim(filename), trim(detail)
        end if
        error stop trim(message)
    end subroutine configuration_error

end module md_runner_module
