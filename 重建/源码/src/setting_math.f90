module setting_math
    implicit none
    private
    integer, parameter, public :: wk = selected_int_kind(36)
    integer(wk), parameter, public :: identity_w(3,3) = reshape( &
        [1_wk,0_wk,0_wk,0_wk,1_wk,0_wk,0_wk,0_wk,1_wk], [3,3])
    integer, parameter, public :: solved = 0, inconsistent = 1, arithmetic_bound = 2
    integer(wk), parameter :: reduction_limit = 1000000000000_wk
    public :: adjugate, determinant_w, reduce_fraction, solve_mod_one

contains
    pure function cross_w(a, b) result(c)
        integer(wk), intent(in) :: a(3), b(3)
        integer(wk) :: c(3)

        c = [a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), a(1)*b(2)-a(2)*b(1)]
    end function cross_w

    pure function adjugate(matrix) result(inverse_numerator)
        integer(wk), intent(in) :: matrix(3,3)
        integer(wk) :: inverse_numerator(3,3)

        inverse_numerator(1,:) = cross_w(matrix(:,2), matrix(:,3))
        inverse_numerator(2,:) = cross_w(matrix(:,3), matrix(:,1))
        inverse_numerator(3,:) = cross_w(matrix(:,1), matrix(:,2))
    end function adjugate

    pure integer(wk) function determinant_w(matrix) result(value)
        integer(wk), intent(in) :: matrix(3,3)

        value = dot_product(matrix(:,1), cross_w(matrix(:,2), matrix(:,3)))
    end function determinant_w

    pure integer(wk) function gcd_w(a, b) result(g)
        integer(wk), intent(in) :: a, b
        integer(wk) :: next, remainder

        g = abs(a)
        next = abs(b)
        do while (next /= 0_wk)
            remainder = mod(g, next)
            g = next
            next = remainder
        end do
    end function gcd_w

    pure subroutine reduce_fraction(numerator, denominator)
        integer(wk), intent(inout) :: numerator(3), denominator
        integer(wk) :: divisor
        integer :: i

        divisor = denominator
        do i = 1, 3
            divisor = gcd_w(divisor, numerator(i))
        end do
        numerator = numerator / divisor
        denominator = denominator / divisor
    end subroutine reduce_fraction

    pure subroutine swap_rows(matrix, rhs, i, j)
        integer(wk), intent(inout) :: matrix(:,:), rhs(:)
        integer, intent(in) :: i, j
        integer(wk) :: row(3), scalar

        row = matrix(i,:)
        matrix(i,:) = matrix(j,:)
        matrix(j,:) = row
        scalar = rhs(i)
        rhs(i) = rhs(j)
        rhs(j) = scalar
    end subroutine swap_rows

    pure subroutine swap_columns(matrix, change, i, j)
        integer(wk), intent(inout) :: matrix(:,:), change(3,3)
        integer, intent(in) :: i, j
        integer(wk) :: column(size(matrix,1)), axis(3)

        column = matrix(:,i)
        matrix(:,i) = matrix(:,j)
        matrix(:,j) = column
        axis = change(:,i)
        change(:,i) = change(:,j)
        change(:,j) = axis
    end subroutine swap_columns

    ! Find a rational x with M*x = targets/scale modulo integer coordinates.
    ! Integer row/column operations isolate pivots. Column operations are stored
    ! in change so that x = change*y after the diagonal system is solved.
    subroutine solve_mod_one(coefficients, targets, scale, numerator, denominator, status)
        integer(wk), intent(in) :: coefficients(:,:), targets(:), scale
        integer(wk), intent(out) :: numerator(3), denominator
        integer, intent(out) :: status
        integer(wk) :: matrix(size(targets),3), rhs(size(targets)), change(3,3)
        integer(wk) :: y(3), pivot_denominator(3), smallest, q, factor, candidate
        integer :: i, j, k, pivot_row, pivot_column, rank, row_count
        logical :: swapped

        denominator = 1_wk
        numerator = 0_wk
        status = arithmetic_bound
        if (scale <= 0_wk .or. scale > reduction_limit) return
        row_count = size(targets)
        if (size(coefficients,1) /= row_count .or. size(coefficients,2) /= 3) return
        if (maxval(abs(coefficients)) > reduction_limit) return
        matrix = coefficients
        rhs = modulo(targets, scale)
        change = identity_w
        rank = 0

        do k = 1, min(3,row_count)
            smallest = huge(smallest)
            pivot_row = 0
            pivot_column = 0
            do i = k, row_count
                do j = k, 3
                    candidate = abs(matrix(i,j))
                    if (candidate == 0_wk .or. candidate >= smallest) cycle
                    smallest = candidate
                    pivot_row = i
                    pivot_column = j
                end do
            end do
            if (pivot_row == 0) exit
            call swap_rows(matrix, rhs, k, pivot_row)
            call swap_columns(matrix, change, k, pivot_column)
            do
                swapped = .false.
                do i = k+1, row_count
                    q = matrix(i,k) / matrix(k,k)
                    matrix(i,:) = matrix(i,:) - q*matrix(k,:)
                    rhs(i) = modulo(rhs(i)-q*rhs(k), scale)
                    if (maxval(abs(matrix(i,:))) > reduction_limit) return
                    if (matrix(i,k) == 0_wk) cycle
                    call swap_rows(matrix, rhs, k, i)
                    swapped = .true.
                    exit
                end do
                if (swapped) cycle
                do j = k+1, 3
                    q = matrix(k,j) / matrix(k,k)
                    matrix(:,j) = matrix(:,j) - q*matrix(:,k)
                    change(:,j) = change(:,j) - q*change(:,k)
                    if (maxval(abs(matrix(:,j))) > reduction_limit .or. &
                        maxval(abs(change(:,j))) > reduction_limit) return
                    if (matrix(k,j) == 0_wk) cycle
                    call swap_columns(matrix, change, k, j)
                    swapped = .true.
                    exit
                end do
                if (.not. swapped) exit
            end do
            rank = k
        end do

        status = inconsistent
        if (any(rhs(rank+1:) /= 0_wk)) return
        status = arithmetic_bound
        y = 0_wk
        do i = 1, rank
            pivot_denominator(i) = scale * abs(matrix(i,i))
            factor = pivot_denominator(i) / gcd_w(denominator, pivot_denominator(i))
            if (factor > reduction_limit / denominator) return
            denominator = denominator * factor
        end do
        do i = 1, rank
            y(i) = sign(1_wk, matrix(i,i)) * rhs(i) * (denominator / pivot_denominator(i))
        end do
        numerator = modulo(matmul(change, y), denominator)
        call reduce_fraction(numerator, denominator)
        if (any(modulo(scale*matmul(coefficients,numerator)-denominator*modulo(targets,scale), &
                       scale*denominator) /= 0_wk)) return
        status = solved
    end subroutine solve_mod_one
end module setting_math
