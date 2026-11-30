program molecular_dynamics
    use, intrinsic :: iso_fortran_env, only: output_unit
    use md_kinds,                      only: dp
    use md_driver_module,              only: md_driver
    use md_system_module,              only: md_observables
    use md_topology_module,            only: md_topology
    implicit none

    integer, parameter  :: particles_per_side = 4
    integer, parameter  :: n                  = particles_per_side**3
    real(dp), parameter :: density            = 0.5_dp
    real(dp), parameter :: dt                 = 0.002_dp
    integer, parameter  :: nsteps             = 1000

    type(md_driver)      :: driver
    type(md_observables) :: initial_values, final_values
    type(md_topology)    :: topology
    real(dp)             :: positions(3, n), velocities(3, n)
    real(dp)             :: box_length, spacing, velocity_mean(3)
    real(dp)             :: neighbor_skin
    character(len=1024)  :: force_field_file
    character(len=32)    :: atom_type_name, atom_names(n), atom_types(n), residue_names(n)
    real(dp)             :: charges(n)
    integer              :: residue_ids(n), molecule_ids(n)
    integer              :: i, ix, iy, iz, neighbor_pairs, neighbor_rebuilds, neighbor_cells

    force_field_file = 'data/argon.ff'
    atom_type_name = 'Ar'
    if (command_argument_count() >= 1) call get_command_argument(1, force_field_file)
    if (command_argument_count() >= 2) call get_command_argument(2, atom_type_name)
    atom_names = trim(atom_type_name)
    atom_types = trim(atom_type_name)
    residue_names = trim(atom_type_name)
    charges = 0.0_dp
    residue_ids = [(i, i = 1, n)]
    molecule_ids = [(i, i = 1, n)]

    box_length = (real(n, dp) / density)**(1.0_dp / 3.0_dp)
    spacing = box_length / real(particles_per_side, dp)

    i = 0
    do iz = 0, particles_per_side - 1
        do iy = 0, particles_per_side - 1
            do ix = 0, particles_per_side - 1
                i = i + 1
                positions(:, i) = spacing * ([real(ix, dp), real(iy, dp), real(iz, dp)] + 0.5_dp)
                velocities(:, i) = 0.08_dp * [sin(real(i, dp)), cos(2.0_dp * real(i, dp)), &
                    sin(3.0_dp * real(i, dp))]
            end do
        end do
    end do

    velocity_mean = sum(velocities, dim=2) / real(n, dp)
    do i = 1, n
        velocities(:, i) = velocities(:, i) - velocity_mean
    end do

    call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, molecule_ids)
    call driver%new(positions, velocities, box_length, topology, trim(force_field_file), &
        dt, nsteps, 100)

    write(output_unit, '(A,A)') 'Force field: ', trim(force_field_file)
    write(output_unit, '(A,A)') 'Particle type: ', trim(atom_type_name)
    write(output_unit, '(A,I0,A,F8.4)') 'Running ', n, ' particles in a cubic box of length ', box_length
    call driver%run(initial_values, final_values, output_unit)
    write(output_unit, '(A,A)') 'Pressure unit: ', trim(final_values%pressure_units)
    call driver%neighbor_statistics(neighbor_pairs, neighbor_rebuilds, neighbor_cells, neighbor_skin)
    write(output_unit, '(A,I0,A,I0,A,I0,A,F8.4)') 'Neighbor list: ', neighbor_pairs, &
        ' pairs, ', neighbor_cells, ' cells, ', neighbor_rebuilds, ' builds, skin ', neighbor_skin
    write(output_unit, '(A,ES12.4)') 'Relative energy change: ', &
        abs(final_values%total_energy - initial_values%total_energy) / max(1.0_dp, abs(initial_values%total_energy))

    call driver%kill()
    call topology%kill()
end program molecular_dynamics
