module standard_identification
    use iso_exact, only: ik, cross_product
    use setting_math, only: wk, identity_w, adjugate, determinant_w, solve_mod_one, reduce_fraction, solved
    use hall_catalog_data, only: hall_serial, hall_offset, hall_international, hall_notation, hall_choice, &
                                hall_operations, shifts_denominator
    use subgroups, only: affine_op
    use phase_lattice, only: max_denominator
    implicit none
    private

    integer, parameter :: max_point_order = 48, max_centres = 4, max_shell = 2
    integer(wk), parameter :: max_input_entry = int(max_denominator,wk)**3
    integer, parameter, public :: setting_found = 0, invalid_geometry = 1, setting_unresolved = 2

    type, public :: standard_setting
        integer :: number = 0, hall_number = 0
        character(16) :: international = ''
        character(17) :: hall = ''
        character(6) :: choice = ''
        integer(wk) :: basis(3,3) = identity_w
        integer(wk) :: origin_numerator(3) = 0_wk, origin_denominator = 1_wk
    end type standard_setting

    type :: hall_group
        integer :: number = 0, points = 0, multiplicity = 0
        integer(wk) :: rotations(3,3,max_point_order) = 0_wk, offsets(3,max_point_order) = 0_wk
        integer(wk) :: centres(3,max_centres) = 0_wk
    end type hall_group

    public :: identify_setting

contains
    pure subroutine read_hall(number, expected_points, model)
        integer, intent(in) :: number, expected_points
        type(hall_group), intent(out) :: model
        integer(wk) :: matrix(3,3)
        integer :: first, last, i, j

        model%number = number
        first = hall_offset(number)
        last = hall_offset(number+1)-1
        do i = first, last
            matrix = reshape(int(hall_operations(1:9,i),wk), [3,3])
            if (.not. all(matrix == identity_w)) cycle
            model%multiplicity = model%multiplicity + 1
            model%centres(:,model%multiplicity) = int(hall_operations(10:12,i),wk)
        end do
        if (last-first+1 /= expected_points*model%multiplicity) return

        do i = first, last
            matrix = reshape(int(hall_operations(1:9,i),wk), [3,3])
            do j = 1, model%points
                if (all(matrix == model%rotations(:,:,j))) exit
            end do
            if (j <= model%points) cycle
            model%points = model%points + 1
            model%rotations(:,:,model%points) = matrix
            model%offsets(:,model%points) = int(hall_operations(10:12,i),wk)
        end do
    end subroutine read_hall

    pure function point_signature(rotations) result(signature)
        integer(wk), intent(in) :: rotations(:,:,:)
        integer :: signature(-3:3,2)
        integer(wk) :: trace, d
        integer :: i, parity

        signature = 0
        do i = 1, size(rotations,3)
            trace = rotations(1,1,i) + rotations(2,2,i) + rotations(3,3,i)
            d = determinant_w(rotations(:,:,i))
            if (abs(d) /= 1_wk .or. abs(trace) > 3_wk) then
                signature = -1
                return
            end if
            parity = 1
            if (d < 0_wk) parity = 2
            signature(int(trace),parity) = signature(int(trace),parity) + 1
        end do
    end function point_signature

    subroutine try_basis(primitive, index, local_r, local_t, basis_change, basis_det, model, answer)
        integer(wk), intent(in) :: primitive(3,3), index, local_r(:,:,:), local_t(:,:)
        integer(wk), intent(in) :: basis_change(3,3), basis_det
        type(hall_group), intent(in) :: model
        type(standard_setting), intent(out) :: answer
        integer(wk), parameter :: divisor = int(shifts_denominator,wk)
        integer(wk) :: matrix(3*model%points,3), rhs(3*model%points)
        integer(wk) :: left(3,3), sym_shift(3), local_origin(3), origin_divisor
        integer :: i, j, start, outcome, n

        if (basis_det /= model%multiplicity) return
        do i = 1, model%multiplicity
            if (any(modulo(matmul(basis_change,model%centres(:,i)),divisor) /= 0_wk)) return
        end do

        do i = 1, model%points
            left = matmul(local_r(:,:,i),basis_change)
            do j = 1, model%points
                if (all(left == matmul(basis_change, model%rotations(:,:,j)))) exit
            end do
            if (j > model%points) return
            start = 3*i-2
            matrix(start:start+2,:) = identity_w - local_r(:,:,i)
            sym_shift = matmul(basis_change, model%offsets(:,j))
            rhs(start:start+2) = modulo(divisor*local_t(:,i)-index*sym_shift, divisor*index)
        end do

        call solve_mod_one(matrix, rhs, divisor*index, local_origin, origin_divisor, outcome)
        if (outcome /= solved) return
        n = model%number
        answer%number = n
        answer%hall_number = hall_serial(n)
        answer%international = hall_international(n)
        answer%hall = hall_notation(n)
        answer%choice = hall_choice(n)
        answer%basis = matmul(primitive,basis_change)
        answer%origin_numerator = matmul(primitive,local_origin)
        answer%origin_denominator = origin_divisor
        call reduce_fraction(answer%origin_numerator, answer%origin_denominator)
    end subroutine try_basis

    pure subroutine directions(radius, vectors, count)
        integer, intent(in) :: radius
        integer(wk), intent(out) :: vectors(:,:)
        integer, intent(out) :: count
        integer :: x, y, z, length_squared

        count = 0
        do length_squared = 1, 3*radius**2
            do x = radius, -radius, -1
                do y = radius, -radius, -1
                    do z = radius, -radius, -1
                        if (x*x+y*y+z*z /= length_squared) cycle
                        count = count + 1
                        vectors(:,count) = int([x,y,z],wk)
                    end do
                end do
            end do
        end do
    end subroutine directions

    subroutine search_shell(radius, primitive, index, local_r, local_t, models, answer)
        integer, intent(in) :: radius
        integer(wk), intent(in) :: primitive(3,3), index, local_r(:,:,:), local_t(:,:)
        type(hall_group), intent(in) :: models(:)
        type(standard_setting), intent(out) :: answer
        integer(wk) :: vectors(3,(2*max_shell+1)**3-1), u(3,3), volume, normal(3)
        integer(ik) :: first(3), second(3)
        integer :: i, j, k, n, count

        if (radius == 0) then
            do n = 1, size(models)
                call try_basis(primitive,index,local_r,local_t,identity_w,1_wk,models(n),answer)
                if (answer%number /= 0) return
            end do
            return
        end if
        call directions(radius, vectors, count)
        do i = 1, count
            first = int(vectors(:,i),ik)
            u(:,1) = vectors(:,i)
            do j = 1, count
                second = int(vectors(:,j),ik)
                normal = int(cross_product(first,second),wk)
                if (all(normal == 0_wk)) cycle
                u(:,2) = vectors(:,j)
                do k = 1, count
                    volume = dot_product(normal,vectors(:,k))
                    if (volume < 1_wk .or. volume > max_centres) cycle
                    u(:,3) = vectors(:,k)
                    if (maxval(abs(u)) < radius) cycle
                    if (all(u == identity_w)) cycle
                    do n = 1, size(models)
                        call try_basis(primitive,index,local_r,local_t,u,volume,models(n),answer)
                        if (answer%number /= 0) return
                    end do
                end do
            end do
        end do
    end subroutine search_shell

    subroutine identify_setting(lattice_basis, operations, answer, status)
        integer(ik), intent(in) :: lattice_basis(3,3)
        type(affine_op), intent(in) :: operations(:)
        type(standard_setting), intent(out) :: answer
        integer, intent(out) :: status
        type(hall_group), allocatable :: models(:)
        type(hall_group) :: candidate
        integer(wk) :: rotation_capacity
        integer(wk) :: primitive(3,3), inverse_numerator(3,3), index, composed(3,3)
        integer(wk) :: local_r(3,3,size(operations)), local_t(3,size(operations))
        integer :: signature(-3:3,2), i, j, n, radius, count

        status = invalid_geometry
        count = size(operations)
        if (count < 1 .or. count > max_point_order) return
        primitive = int(lattice_basis,wk)
        if (maxval(abs(primitive)) > max_input_entry) return
        index = determinant_w(primitive)
        if (index < 1_wk .or. index > max_denominator) return
        inverse_numerator = adjugate(primitive)
        ! Bound both products without evaluating any potentially overflowing product.
        ! For a nonsingular integer basis each maximum below is at least one.
        rotation_capacity = huge(index) / maxval(abs(inverse_numerator)) / 9_wk / maxval(abs(primitive))
        do i = 1, count
            ! The search radius bounds U, not U R U^-1 in the input axes.
            if (maxval(abs(int(operations(i)%rotation,wk))) > rotation_capacity) then
                status = setting_unresolved
                return
            end if
            if (maxval(abs(int(operations(i)%translation,wk))) > max_input_entry) return
            composed = matmul(matmul(inverse_numerator,int(operations(i)%rotation,wk)),primitive)
            if (any(modulo(composed,index) /= 0_wk)) return
            local_r(:,:,i) = composed / index
            if (maxval(abs(local_r(:,:,i))) > 1000000000000_wk) then
                status = setting_unresolved
                return
            end if
            local_t(:,i) = matmul(inverse_numerator,int(operations(i)%translation,wk))
            do j = 1, i-1
                if (all(local_r(:,:,j) == local_r(:,:,i))) return
            end do
        end do
        signature = point_signature(local_r)
        if (any(signature < 0)) return
        allocate(models(0))
        do n = 1, size(hall_serial)
            call read_hall(n,count,candidate)
            if (count /= candidate%points) cycle
            if (all(point_signature(candidate%rotations(:,:,1:count)) == signature)) models = [models, candidate]
        end do

        status = setting_unresolved
        if (size(models) == 0) return
        do radius = 0, max_shell
            call search_shell(radius,primitive,index,local_r,local_t,models,answer)
            if (answer%number == 0) cycle
            status = setting_found
            return
        end do
    end subroutine identify_setting
end module standard_identification
