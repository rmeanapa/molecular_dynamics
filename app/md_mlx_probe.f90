!@descr: optional mlx-fortran transfer, FFT, synchronization and memory capability probe
program md_mlx_probe
    use, intrinsic :: iso_fortran_env, only: int64
    use md_kinds,                     only: sp, dp
    use md_box_module,                only: md_box
    use md_pme_module,                only: md_pme_solver
    use md_precision_module,          only: md_precision_report, compare_force_evaluations
    use md_topology_module,           only: md_topology
    use mlxf,                         only: mlx_array, mlx_from, mlx_to, mlx_eval, mlx_synchronize, &
        mlx_fftn, mlx_ifftn, mlx_device_count, mlx_default_device, mlx_set_default_device, &
        mlx_active_memory, mlx_peak_memory, mlx_reset_peak_memory, mlx_clear_cache, &
        mlx_live_count, mlx_last_error, mlxf_runtime_description, MLX_DEVICES
    implicit none

    integer :: initial_device, initial_handles

    initial_device = mlx_default_device()
    initial_handles = mlx_live_count()
    write(*, '(A)') 'MLX molecular-dynamics capability probe'
    write(*, '(A)') trim(mlxf_runtime_description())

    if (mlx_device_count(MLX_DEVICES%cpu) > 0) then
        call probe_device(MLX_DEVICES%cpu, 'CPU')
    end if
    if (mlx_device_count(MLX_DEVICES%gpu) > 0) then
        call probe_device(MLX_DEVICES%gpu, 'GPU')
        call probe_pme_backend()
    else
        write(*, '(A)') 'GPU: unavailable; GPU probe skipped'
    end if

    call mlx_set_default_device(initial_device)
    if (mlx_live_count() /= initial_handles) error stop 'MLX probe leaked array handles'
    write(*, '(A)') 'MLX capability probe passed.'

contains

    subroutine probe_pme_backend()
        type(md_box)              :: box, changed_box
        type(md_pme_solver)       :: cpu_pme, mlx_pme
        type(md_precision_report) :: report
        type(md_topology)         :: topology
        character(len=2)          :: atom_names(4), atom_types(4), residue_names(4)
        real(dp)                  :: positions(3, 4), charges(4), vectors(3, 3), changed_vectors(3, 3)
        real(dp)                  :: cpu_energy, cpu_forces(3, 4), cpu_virial(3, 3)
        real(dp)                  :: mlx_energy, mlx_forces(3, 4), mlx_virial(3, 3)
        integer                   :: residue_ids(4), molecule_ids(4)

        atom_names = ['A1', 'A2', 'A3', 'A4']
        atom_types = 'A'
        residue_names = 'R'
        charges = [0.8_dp, -0.7_dp, 0.45_dp, -0.50_dp]
        residue_ids = 1
        molecule_ids = [1, 2, 3, 4]
        positions(:, 1) = [1.15_dp, 1.40_dp, 1.75_dp]
        positions(:, 2) = [3.05_dp, 2.20_dp, 2.65_dp]
        positions(:, 3) = [5.30_dp, 4.10_dp, 3.25_dp]
        positions(:, 4) = [7.15_dp, 6.25_dp, 5.55_dp]
        vectors = reshape([9.0_dp, 0.0_dp, 0.0_dp, 1.1_dp, 8.5_dp, 0.0_dp, &
            0.4_dp, 0.7_dp, 8.0_dp], [3, 3])

        call box%new(vectors)
        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, molecule_ids)
        call cpu_pme%new(0.85_dp, [16, 16, 16], 'cpu')
        call mlx_pme%new(0.85_dp, [16, 16, 16], 'mlx')
        call cpu_pme%compute_reciprocal(positions, charges, box, topology, 1.0_dp, &
            cpu_energy, cpu_forces, cpu_virial)
        call mlx_pme%compute_reciprocal(positions, charges, box, topology, 1.0_dp, &
            mlx_energy, mlx_forces, mlx_virial)
        report = compare_force_evaluations(cpu_energy, cpu_forces, cpu_virial, &
            mlx_energy, mlx_forces, mlx_virial)
        if (.not. report%acceptable()) error stop 'MLX PME exceeds the mixed-precision contract'
        if (trim(mlx_pme%backend()) /= 'mlx-complex64-fftn') then
            error stop 'MLX PME reported the wrong backend'
        end if

        call mlx_pme%compute_reciprocal(positions, charges, box, topology, 1.0_dp, &
            mlx_energy, mlx_forces, mlx_virial)
        report = compare_force_evaluations(cpu_energy, cpu_forces, cpu_virial, &
            mlx_energy, mlx_forces, mlx_virial)
        if (.not. report%acceptable()) error stop 'MLX PME cache reuse changed the result'

        changed_vectors = vectors
        changed_vectors(:, 1) = 1.01_dp * changed_vectors(:, 1)
        call changed_box%new(changed_vectors)
        call cpu_pme%compute_reciprocal(positions, charges, changed_box, topology, 1.0_dp, &
            cpu_energy, cpu_forces, cpu_virial)
        call mlx_pme%compute_reciprocal(positions, charges, changed_box, topology, 1.0_dp, &
            mlx_energy, mlx_forces, mlx_virial)
        report = compare_force_evaluations(cpu_energy, cpu_forces, cpu_virial, &
            mlx_energy, mlx_forces, mlx_virial)
        if (.not. report%acceptable()) error stop 'MLX PME cache invalidation changed the result'

        write(*, '(A)') 'MLX reciprocal-space PME:'
        write(*, '(A,ES12.4)') '  force relative L2 error:  ', report%force_relative_l2
        write(*, '(A,ES12.4)') '  force relative max error: ', report%force_relative_max
        write(*, '(A,ES12.4)') '  energy relative error:    ', report%energy_relative
        write(*, '(A,ES12.4)') '  virial relative L2 error: ', report%virial_relative_l2
        write(*, '(A,ES12.4)') '  net-force relative error: ', report%net_force_relative

        call mlx_pme%kill()
        call cpu_pme%kill()
        call topology%kill()
        call changed_box%kill()
        call box%kill()
    end subroutine probe_pme_backend

    subroutine probe_device(device, label)
        integer,          intent(in) :: device
        character(len=*), intent(in) :: label
        integer, parameter           :: grid = 32, evaluations = 20, transfers = 50
        type(mlx_array)               :: source, transformed, restored, transfer_array
        real(sp)                      :: real_input(64, 64), real_output(64, 64)
        complex(sp)                   :: fft_input(grid, grid, grid), fft_output(grid, grid, grid)
        real(dp)                      :: error2, input_norm2, relative_error
        real(dp)                      :: evaluation_microseconds, transfer_microseconds
        real(dp)                      :: active_mebibytes, peak_mebibytes
        integer(int64)                :: count_rate, finish_count, start_count
        integer                       :: i, j, k, repeat, status, handles_before

        call mlx_set_default_device(device, status=status)
        call require_success(status, label//' device selection')
        handles_before = mlx_live_count()
        do j = 1, size(real_input, 2)
            do i = 1, size(real_input, 1)
                real_input(i, j) = sin(real(i + 3 * j, sp) / 17.0_sp)
            end do
        end do
        do k = 1, grid
            do j = 1, grid
                do i = 1, grid
                    fft_input(i, j, k) = cmplx(sin(real(i + 2 * j + 3 * k, sp) / 19.0_sp), &
                        cos(real(3 * i - j + 2 * k, sp) / 23.0_sp), sp)
                end do
            end do
        end do

        call system_clock(start_count, count_rate)
        do repeat = 1, transfers
            transfer_array = mlx_from(real_input)
            call mlx_to(real_output, transfer_array, status=status)
            call require_success(status, label//' real transfer')
            call transfer_array%kill()
        end do
        call system_clock(finish_count)
        transfer_microseconds = elapsed_microseconds(start_count, finish_count, count_rate, transfers)
        if (any(real_output /= real_input)) error stop 'MLX real transfer changed values'

        source = mlx_from(fft_input)
        transformed = mlx_fftn(source)
        restored = mlx_ifftn(transformed)
        call mlx_to(fft_output, restored, status=status)
        call require_success(status, label//' FFT round trip')
        error2 = 0.0_dp
        input_norm2 = 0.0_dp
        do k = 1, grid
            do j = 1, grid
                do i = 1, grid
                    error2 = error2 + real(abs(fft_output(i, j, k) - fft_input(i, j, k))**2, dp)
                    input_norm2 = input_norm2 + real(abs(fft_input(i, j, k))**2, dp)
                end do
            end do
        end do
        relative_error = sqrt(error2 / input_norm2)
        if (relative_error > 5.0e-5_dp) error stop 'MLX FFT round-trip error exceeds the probe limit'
        call transformed%kill()
        call restored%kill()

        call evaluate_fft_round_trip(source, label)
        call mlx_reset_peak_memory()
        call system_clock(start_count, count_rate)
        do repeat = 1, evaluations
            call evaluate_fft_round_trip(source, label)
        end do
        call system_clock(finish_count)
        evaluation_microseconds = elapsed_microseconds(start_count, finish_count, count_rate, evaluations)
        active_mebibytes = real(mlx_active_memory(), dp) / 1048576.0_dp
        peak_mebibytes = real(mlx_peak_memory(), dp) / 1048576.0_dp

        call source%kill()
        call mlx_synchronize(status=status)
        call require_success(status, label//' synchronization')
        call mlx_clear_cache()
        if (mlx_live_count() /= handles_before) error stop 'MLX device probe leaked array handles'

        write(*, '(A)') trim(label)//':'
        write(*, '(A,F12.3)') '  real transfer round trip (us): ', transfer_microseconds
        write(*, '(A,ES12.4)') '  complex FFT relative L2 error: ', relative_error
        write(*, '(A,F12.3)') '  3-D FFT round trip (us):      ', evaluation_microseconds
        write(*, '(A,F12.3)') '  active memory with input (MiB): ', active_mebibytes
        write(*, '(A,F12.3)') '  peak FFT memory (MiB):          ', peak_mebibytes
    end subroutine probe_device

    subroutine evaluate_fft_round_trip(source, label)
        type(mlx_array),  intent(in) :: source
        character(len=*), intent(in) :: label
        type(mlx_array)              :: transformed, restored
        integer                      :: status

        transformed = mlx_fftn(source)
        restored = mlx_ifftn(transformed)
        call mlx_eval(restored, status=status)
        call require_success(status, label//' FFT evaluation')
        call transformed%kill()
        call restored%kill()
    end subroutine evaluate_fft_round_trip

    real(dp) function elapsed_microseconds(start_count, finish_count, count_rate, repeats)
        integer(int64), intent(in) :: start_count, finish_count, count_rate
        integer,        intent(in) :: repeats

        elapsed_microseconds = 1.0e6_dp * real(finish_count - start_count, dp) / &
            (real(count_rate, dp) * real(repeats, dp))
    end function elapsed_microseconds

    subroutine require_success(status, operation)
        integer,          intent(in) :: status
        character(len=*), intent(in) :: operation

        if (status /= 0) then
            write(*, '(A)') trim(operation)//': '//trim(mlx_last_error())
            error stop 'MLX capability probe operation failed'
        end if
    end subroutine require_success

end program md_mlx_probe
