module md_neighbor_list_module
    use md_kinds,      only: dp
    use md_box_module, only: md_box
    implicit none
    private

    public :: md_neighbor_list

    type :: md_neighbor_list
        private
        integer               :: n_atoms    = 0
        integer               :: n_pairs    = 0
        integer               :: n_cells(3) = 0
        integer               :: rebuilds   = 0
        type(md_box)          :: box
        real(dp)              :: cutoff        = 0.0_dp
        real(dp)              :: skin_distance = 0.0_dp
        real(dp), allocatable :: reference_positions(:,:)
        integer, allocatable  :: pairs(:,:)
        logical               :: is_constructed = .false.
    contains
        procedure, private :: new_cubic => neighbor_list_new_cubic
        procedure, private :: new_box   => neighbor_list_new_box
        generic :: new => new_cubic, new_box
        procedure          :: update        => neighbor_list_update
        procedure          :: pair_count    => neighbor_list_pair_count
        procedure          :: pair          => neighbor_list_pair
        procedure          :: rebuild_count => neighbor_list_rebuild_count
        procedure          :: cell_count    => neighbor_list_cell_count
        procedure          :: skin          => neighbor_list_skin
        procedure          :: kill          => neighbor_list_kill
        procedure, private :: build         => neighbor_list_build
        final :: neighbor_list_finalize
    end type md_neighbor_list

contains

    subroutine neighbor_list_new_cubic(self, positions, box_length, cutoff, skin)
        class(md_neighbor_list), intent(inout) :: self
        real(dp),                intent(in)    :: positions(:,:), box_length, cutoff, skin

        type(md_box) :: box

        call box%new(box_length)
        call self%new_box(positions, box, cutoff, skin)
    end subroutine neighbor_list_new_cubic

    subroutine neighbor_list_new_box(self, positions, box, cutoff, skin)
        class(md_neighbor_list), intent(inout) :: self
        real(dp),                intent(in)    :: positions(:,:), cutoff, skin
        type(md_box),            intent(in)    :: box
        integer                                :: direction
        real(dp)                               :: minimum_height

        call self%kill()
        if (size(positions, 1) /= 3 .or. size(positions, 2) < 2) then
            error stop 'neighbor-list positions must have shape (3,n), n >= 2'
        end if
        if (.not. box%loaded()) error stop 'neighbor list needs a constructed box'
        minimum_height = box%minimum_height()
        if (cutoff <= 0.0_dp .or. cutoff > 0.5_dp * minimum_height) then
            error stop 'neighbor-list cutoff exceeds half the minimum box height'
        end if
        if (skin <= 0.0_dp) error stop 'neighbor-list skin must be positive'

        self%n_atoms = size(positions, 2)
        self%box = box
        self%cutoff = cutoff
        self%skin_distance = skin
        do direction = 1, 3
            self%n_cells(direction) = max(1, int(box%height(direction) / (cutoff + skin)))
        end do
        allocate(self%reference_positions(3, self%n_atoms))
        self%is_constructed = .true.
        call self%build(positions)
    end subroutine neighbor_list_new_box

    subroutine neighbor_list_update(self, positions, rebuilt)
        class(md_neighbor_list), intent(inout)         :: self
        real(dp),                intent(in)            :: positions(:,:)
        logical,                 optional, intent(out) :: rebuilt
        real(dp)                               :: displacement(3), threshold2
        integer                                :: i
        logical                                :: must_rebuild

        if (.not. self%is_constructed) error stop 'neighbor list is not constructed'
        if (size(positions, 1) /= 3 .or. size(positions, 2) /= self%n_atoms) then
            error stop 'neighbor-list update has the wrong position shape'
        end if

        threshold2 = (0.5_dp * self%skin_distance)**2
        must_rebuild = .false.
        do i = 1, self%n_atoms
            displacement = self%box%minimum_image(positions(:, i) - self%reference_positions(:, i))
            if (sum(displacement**2) > threshold2) then
                must_rebuild = .true.
                exit
            end if
        end do
        if (must_rebuild) call self%build(positions)
        if (present(rebuilt)) rebuilt = must_rebuild
    end subroutine neighbor_list_update

    subroutine neighbor_list_build(self, positions)
        class(md_neighbor_list), intent(inout) :: self
        real(dp),                intent(in)    :: positions(:,:)
        integer, allocatable                   :: head(:), next_atom(:), candidate_atoms(:), work_pairs(:,:)
        integer, allocatable                   :: exact_pairs(:,:)
        integer                                :: atom, other, cell, neighbor_cells(27), n_neighbor_cells
        integer                                :: candidates, capacity, pair_total, neighbor_index, candidate_index
        real(dp)                               :: displacement(3), list_radius2

        allocate(head(product(self%n_cells)), next_atom(self%n_atoms), &
            candidate_atoms(self%n_atoms))
        head = 0
        next_atom = 0
        do atom = self%n_atoms, 1, -1
            cell = position_cell(positions(:, atom), self%box, self%n_cells)
            next_atom(atom) = head(cell)
            head(cell) = atom
        end do

        capacity = max(16 * self%n_atoms, 1)
        allocate(work_pairs(2, capacity))
        pair_total = 0
        list_radius2 = (self%cutoff + self%skin_distance)**2
        do atom = 1, self%n_atoms - 1
            cell = position_cell(positions(:, atom), self%box, self%n_cells)
            call surrounding_cells(cell, self%n_cells, neighbor_cells, n_neighbor_cells)
            candidates = 0
            do neighbor_index = 1, n_neighbor_cells
                other = head(neighbor_cells(neighbor_index))
                do while (other /= 0)
                    if (other > atom) then
                        candidates = candidates + 1
                        candidate_atoms(candidates) = other
                    end if
                    other = next_atom(other)
                end do
            end do
            call sort_integers(candidate_atoms, candidates)
            do candidate_index = 1, candidates
                other = candidate_atoms(candidate_index)
                displacement = self%box%minimum_image(positions(:, atom) - positions(:, other))
                if (sum(displacement**2) <= list_radius2) then
                    call append_pair(work_pairs, capacity, pair_total, atom, other)
                end if
            end do
        end do

        allocate(exact_pairs(2, pair_total))
        if (pair_total > 0) exact_pairs = work_pairs(:, 1:pair_total)
        call move_alloc(exact_pairs, self%pairs)
        self%n_pairs = pair_total
        self%reference_positions = positions
        call self%box%wrap_positions(self%reference_positions)
        self%rebuilds = self%rebuilds + 1
    end subroutine neighbor_list_build

    subroutine append_pair(pairs, capacity, pair_total, first_atom, second_atom)
        integer, allocatable, intent(inout) :: pairs(:,:)
        integer, intent(inout)              :: capacity, pair_total
        integer, intent(in)                 :: first_atom, second_atom
        integer, allocatable                :: grown(:,:)

        if (pair_total == capacity) then
            allocate(grown(2, 2 * capacity))
            grown(:, 1:capacity) = pairs
            call move_alloc(grown, pairs)
            capacity = 2 * capacity
        end if
        pair_total = pair_total + 1
        pairs(:, pair_total) = [first_atom, second_atom]
    end subroutine append_pair

    subroutine surrounding_cells(center, cells_per_direction, cells, count)
        integer, intent(in)  :: center, cells_per_direction(3)
        integer, intent(out) :: cells(27), count
        integer              :: center_coordinates(3), coordinates(3), dx, dy, dz, candidate

        call cell_coordinates(center, cells_per_direction, center_coordinates)
        count = 0
        do dz = -1, 1
            do dy = -1, 1
                do dx = -1, 1
                    coordinates = modulo(center_coordinates + [dx, dy, dz], cells_per_direction)
                    candidate = linear_cell(coordinates, cells_per_direction)
                    if (count == 0 .or. .not. any(cells(1:count) == candidate)) then
                        count = count + 1
                        cells(count) = candidate
                    end if
                end do
            end do
        end do
    end subroutine surrounding_cells

    integer function position_cell(position, box, cells_per_direction)
        real(dp),     intent(in) :: position(3)
        type(md_box), intent(in) :: box
        integer,      intent(in) :: cells_per_direction(3)
        integer                  :: coordinates(3)
        real(dp)                 :: fractional(3)

        fractional = modulo(box%fractional_coordinates(position), 1.0_dp)
        coordinates = min(cells_per_direction - 1, &
            int(fractional * real(cells_per_direction, dp)))
        position_cell = linear_cell(coordinates, cells_per_direction)
    end function position_cell

    integer function linear_cell(coordinates, cells_per_direction)
        integer, intent(in) :: coordinates(3), cells_per_direction(3)
        linear_cell = 1 + coordinates(1) + cells_per_direction(1) * &
            (coordinates(2) + cells_per_direction(2) * coordinates(3))
    end function linear_cell

    subroutine cell_coordinates(cell, cells_per_direction, coordinates)
        integer, intent(in)  :: cell, cells_per_direction(3)
        integer, intent(out) :: coordinates(3)
        integer              :: value

        value = cell - 1
        coordinates(1) = modulo(value, cells_per_direction(1))
        value = value / cells_per_direction(1)
        coordinates(2) = modulo(value, cells_per_direction(2))
        coordinates(3) = value / cells_per_direction(2)
    end subroutine cell_coordinates

    subroutine sort_integers(values, count)
        integer, intent(inout) :: values(:)
        integer, intent(in)    :: count
        integer                :: i, j, value

        do i = 2, count
            value = values(i)
            j = i - 1
            do while (j >= 1)
                if (values(j) <= value) exit
                values(j + 1) = values(j)
                j = j - 1
            end do
            values(j + 1) = value
        end do
    end subroutine sort_integers

    integer function neighbor_list_pair_count(self)
        class(md_neighbor_list), intent(in) :: self
        neighbor_list_pair_count = self%n_pairs
    end function neighbor_list_pair_count

    subroutine neighbor_list_pair(self, index, first_atom, second_atom)
        class(md_neighbor_list), intent(in)  :: self
        integer,                 intent(in)  :: index
        integer,                 intent(out) :: first_atom, second_atom

        if (.not. self%is_constructed) error stop 'neighbor list is not constructed'
        if (index < 1 .or. index > self%n_pairs) error stop 'neighbor-list pair index is out of range'
        first_atom = self%pairs(1, index)
        second_atom = self%pairs(2, index)
    end subroutine neighbor_list_pair

    integer function neighbor_list_rebuild_count(self)
        class(md_neighbor_list), intent(in) :: self
        neighbor_list_rebuild_count = self%rebuilds
    end function neighbor_list_rebuild_count

    integer function neighbor_list_cell_count(self)
        class(md_neighbor_list), intent(in) :: self
        neighbor_list_cell_count = product(self%n_cells)
    end function neighbor_list_cell_count

    real(dp) function neighbor_list_skin(self)
        class(md_neighbor_list), intent(in) :: self
        neighbor_list_skin = self%skin_distance
    end function neighbor_list_skin

    subroutine neighbor_list_kill(self)
        class(md_neighbor_list), intent(inout) :: self

        if (allocated(self%reference_positions)) deallocate(self%reference_positions)
        if (allocated(self%pairs)) deallocate(self%pairs)
        self%n_atoms = 0
        self%n_pairs = 0
        self%n_cells = 0
        self%rebuilds = 0
        call self%box%kill()
        self%cutoff = 0.0_dp
        self%skin_distance = 0.0_dp
        self%is_constructed = .false.
    end subroutine neighbor_list_kill

    subroutine neighbor_list_finalize(self)
        type(md_neighbor_list), intent(inout) :: self
        call self%kill()
    end subroutine neighbor_list_finalize

end module md_neighbor_list_module
