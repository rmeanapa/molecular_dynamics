module md_box_module
    use md_kinds, only: dp
    implicit none
    private

    public :: md_box

    type :: md_box
        private
        real(dp) :: matrix(3, 3)             = 0.0_dp
        real(dp) :: inverse(3, 3)            = 0.0_dp
        real(dp) :: perpendicular_heights(3) = 0.0_dp
        real(dp) :: orthorhombic_lengths(3)  = 0.0_dp
        real(dp) :: volume_value             = 0.0_dp
        logical  :: is_orthorhombic           = .false.
        logical  :: is_constructed           = .false.
    contains
        procedure, private :: new_cubic     => box_new_cubic
        procedure, private :: new_triclinic => box_new_triclinic
        generic :: new => new_cubic, new_triclinic
        procedure :: minimum_image          => box_minimum_image
        procedure :: wrap_position          => box_wrap_position
        procedure :: wrap_positions         => box_wrap_positions
        procedure :: fractional_coordinates => box_fractional_coordinates
        procedure :: cartesian_coordinates  => box_cartesian_coordinates
        procedure :: vectors                => box_vectors
        procedure :: height                 => box_height
        procedure :: minimum_height         => box_minimum_height
        procedure :: volume                 => box_volume
        procedure :: loaded                 => box_loaded
        procedure :: kill                   => box_kill
    end type md_box

contains

    subroutine box_new_cubic(self, length)
        class(md_box), intent(inout) :: self
        real(dp),      intent(in)    :: length
        real(dp)                     :: vectors(3, 3)

        if (length <= 0.0_dp) error stop 'cubic box length must be positive'
        vectors = 0.0_dp
        vectors(1, 1) = length
        vectors(2, 2) = length
        vectors(3, 3) = length
        call self%new_triclinic(vectors)
    end subroutine box_new_cubic

    subroutine box_new_triclinic(self, vectors)
        class(md_box), intent(inout) :: self
        real(dp),      intent(in)    :: vectors(3, 3)
        real(dp)                     :: determinant, face_normal(3), orthorhombic_matrix(3, 3)
        real(dp)                     :: orthorhombic_tolerance
        integer                      :: i

        call self%kill()
        determinant = determinant_3x3(vectors)
        if (determinant <= 0.0_dp) then
            error stop 'box vectors must form a right-handed cell with positive volume'
        end if
        self%matrix = vectors
        self%inverse = inverse_3x3(vectors, determinant)
        self%volume_value = determinant
        orthorhombic_matrix = 0.0_dp
        orthorhombic_matrix(1, 1) = vectors(1, 1)
        orthorhombic_matrix(2, 2) = vectors(2, 2)
        orthorhombic_matrix(3, 3) = vectors(3, 3)
        orthorhombic_tolerance = 16.0_dp * epsilon(1.0_dp) * max(1.0_dp, maxval(abs(vectors)))
        self%is_orthorhombic = maxval(abs(vectors - orthorhombic_matrix)) <= orthorhombic_tolerance .and. &
            vectors(1, 1) > 0.0_dp .and. vectors(2, 2) > 0.0_dp .and. vectors(3, 3) > 0.0_dp
        if (self%is_orthorhombic) then
            self%orthorhombic_lengths = [vectors(1, 1), vectors(2, 2), vectors(3, 3)]
        end if
        do i = 1, 3
            select case (i)
            case (1)
                face_normal = cross_product(vectors(:, 2), vectors(:, 3))
            case (2)
                face_normal = cross_product(vectors(:, 3), vectors(:, 1))
            case (3)
                face_normal = cross_product(vectors(:, 1), vectors(:, 2))
            end select
            if (sum(face_normal**2) <= tiny(1.0_dp)) error stop 'box vectors are singular'
            self%perpendicular_heights(i) = determinant / sqrt(sum(face_normal**2))
        end do
        self%is_constructed = .true.
    end subroutine box_new_triclinic

    function box_minimum_image(self, displacement) result(wrapped)
        class(md_box), intent(in) :: self
        real(dp),      intent(in) :: displacement(3)
        real(dp)                  :: wrapped(3), fractional(3), candidate(3), distance2, best_distance2
        integer                   :: nearest(3), offset(3), direction, dx, dy, dz

        call require_box(self)
        if (self%is_orthorhombic) then
            do direction = 1, 3
                wrapped(direction) = displacement(direction) - self%orthorhombic_lengths(direction) * &
                    anint(displacement(direction) / self%orthorhombic_lengths(direction))
                if (abs(wrapped(direction) + 0.5_dp * self%orthorhombic_lengths(direction)) <= &
                        spacing(0.5_dp * self%orthorhombic_lengths(direction))) then
                    wrapped(direction) = -wrapped(direction)
                end if
            end do
            return
        end if
        fractional = matmul(self%inverse, displacement)
        nearest = nint(fractional)
        best_distance2 = huge(1.0_dp)
        wrapped = 0.0_dp
        do dz = -1, 1
            do dy = -1, 1
                do dx = -1, 1
                    offset = nearest + [dx, dy, dz]
                    candidate = matmul(self%matrix, fractional - real(offset, dp))
                    distance2 = sum(candidate**2)
                    if (distance2 < best_distance2) then
                        best_distance2 = distance2
                        wrapped = candidate
                    end if
                end do
            end do
        end do
    end function box_minimum_image

    function box_wrap_position(self, position) result(wrapped)
        class(md_box), intent(in) :: self
        real(dp),      intent(in) :: position(3)
        real(dp)                  :: wrapped(3), fractional(3)

        call require_box(self)
        fractional = modulo(matmul(self%inverse, position), 1.0_dp)
        wrapped = matmul(self%matrix, fractional)
    end function box_wrap_position

    subroutine box_wrap_positions(self, positions)
        class(md_box), intent(in)    :: self
        real(dp),      intent(inout) :: positions(:,:)
        integer                   :: i

        call require_box(self)
        if (size(positions, 1) /= 3) error stop 'positions must have three Cartesian components'
        do i = 1, size(positions, 2)
            positions(:, i) = self%wrap_position(positions(:, i))
        end do
    end subroutine box_wrap_positions

    function box_fractional_coordinates(self, position) result(fractional)
        class(md_box), intent(in) :: self
        real(dp),      intent(in) :: position(3)
        real(dp)                  :: fractional(3)
        call require_box(self)
        fractional = matmul(self%inverse, position)
    end function box_fractional_coordinates

    function box_cartesian_coordinates(self, fractional) result(position)
        class(md_box), intent(in) :: self
        real(dp),      intent(in) :: fractional(3)
        real(dp)                  :: position(3)
        call require_box(self)
        position = matmul(self%matrix, fractional)
    end function box_cartesian_coordinates

    subroutine box_vectors(self, vectors)
        class(md_box), intent(in)  :: self
        real(dp),      intent(out) :: vectors(3, 3)
        call require_box(self)
        vectors = self%matrix
    end subroutine box_vectors

    real(dp) function box_height(self, direction)
        class(md_box), intent(in) :: self
        integer,       intent(in) :: direction
        call require_box(self)
        if (direction < 1 .or. direction > 3) error stop 'box height direction is out of range'
        box_height = self%perpendicular_heights(direction)
    end function box_height

    real(dp) function box_minimum_height(self)
        class(md_box), intent(in) :: self
        call require_box(self)
        box_minimum_height = minval(self%perpendicular_heights)
    end function box_minimum_height

    real(dp) function box_volume(self)
        class(md_box), intent(in) :: self
        call require_box(self)
        box_volume = self%volume_value
    end function box_volume

    logical function box_loaded(self)
        class(md_box), intent(in) :: self
        box_loaded = self%is_constructed
    end function box_loaded

    subroutine require_box(self)
        class(md_box), intent(in) :: self
        if (.not. self%is_constructed) error stop 'simulation box is not constructed'
    end subroutine require_box

    pure real(dp) function determinant_3x3(matrix)
        real(dp), intent(in) :: matrix(3, 3)
        determinant_3x3 = matrix(1, 1) * (matrix(2, 2) * matrix(3, 3) - &
            matrix(2, 3) * matrix(3, 2)) - matrix(1, 2) * &
            (matrix(2, 1) * matrix(3, 3) - matrix(2, 3) * matrix(3, 1)) + &
            matrix(1, 3) * (matrix(2, 1) * matrix(3, 2) - matrix(2, 2) * matrix(3, 1))
    end function determinant_3x3

    pure function inverse_3x3(matrix, determinant) result(inverse)
        real(dp), intent(in) :: matrix(3, 3), determinant
        real(dp)             :: inverse(3, 3)

        inverse(1, 1) = (matrix(2, 2) * matrix(3, 3) - matrix(2, 3) * matrix(3, 2)) / determinant
        inverse(1, 2) = (matrix(1, 3) * matrix(3, 2) - matrix(1, 2) * matrix(3, 3)) / determinant
        inverse(1, 3) = (matrix(1, 2) * matrix(2, 3) - matrix(1, 3) * matrix(2, 2)) / determinant
        inverse(2, 1) = (matrix(2, 3) * matrix(3, 1) - matrix(2, 1) * matrix(3, 3)) / determinant
        inverse(2, 2) = (matrix(1, 1) * matrix(3, 3) - matrix(1, 3) * matrix(3, 1)) / determinant
        inverse(2, 3) = (matrix(1, 3) * matrix(2, 1) - matrix(1, 1) * matrix(2, 3)) / determinant
        inverse(3, 1) = (matrix(2, 1) * matrix(3, 2) - matrix(2, 2) * matrix(3, 1)) / determinant
        inverse(3, 2) = (matrix(1, 2) * matrix(3, 1) - matrix(1, 1) * matrix(3, 2)) / determinant
        inverse(3, 3) = (matrix(1, 1) * matrix(2, 2) - matrix(1, 2) * matrix(2, 1)) / determinant
    end function inverse_3x3

    pure function cross_product(first, second) result(product)
        real(dp), intent(in) :: first(3), second(3)
        real(dp)             :: product(3)
        product = [first(2) * second(3) - first(3) * second(2), &
            first(3) * second(1) - first(1) * second(3), &
            first(1) * second(2) - first(2) * second(1)]
    end function cross_product

    subroutine box_kill(self)
        class(md_box), intent(inout) :: self
        self%matrix = 0.0_dp
        self%inverse = 0.0_dp
        self%perpendicular_heights = 0.0_dp
        self%orthorhombic_lengths = 0.0_dp
        self%volume_value = 0.0_dp
        self%is_orthorhombic = .false.
        self%is_constructed = .false.
    end subroutine box_kill

end module md_box_module
