program md_run
    use, intrinsic :: iso_fortran_env, only: error_unit
    use md_runner_module,              only: run_configuration
    implicit none

    character(len=1024) :: configuration_file

    if (command_argument_count() /= 1) then
        write(error_unit, '(A)') 'Usage: md_run <configuration-file>'
        error stop 2
    end if
    call get_command_argument(1, configuration_file)
    call run_configuration(trim(configuration_file))
end program md_run
