module iso_exact
    use iso_fortran_env, only: int64
    implicit none
    private
    integer, parameter, public :: ik = int64
    integer(ik), parameter, public :: identity(3,3) = reshape( &
        [1_ik, 0_ik, 0_ik, 0_ik, 1_ik, 0_ik, 0_ik, 0_ik, 1_ik], [3,3])
    public :: gcd, bezout, cross_product, determinant, primitive_direction

contains
    pure integer(ik) function gcd(a, b) result(common)
        integer(ik), intent(in) :: a, b
        integer(ik) :: next, remainder

        common = abs(a)
        next = abs(b)
        do while (next /= 0_ik)
            remainder = mod(common, next)
            common = next
            next = remainder
        end do
    end function gcd

    ! Inputs are nonnegative. Return a*x + b*y = divisor >= 0.
    pure subroutine bezout(a, b, divisor, x, y)
        integer(ik), intent(in) :: a, b
        integer(ik), intent(out) :: divisor, x, y
        integer(ik) :: next, next_x, next_y, quotient, tmp

        divisor = a
        next = b
        x = 1_ik
        next_x = 0_ik
        y = 0_ik
        next_y = 1_ik
        do while (next /= 0_ik)
            quotient = divisor / next
            tmp = divisor - quotient * next
            divisor = next
            next = tmp
            tmp = x - quotient * next_x
            x = next_x
            next_x = tmp
            tmp = y - quotient * next_y
            y = next_y
            next_y = tmp
        end do
    end subroutine bezout

    pure function cross_product(a, b) result(c)
        integer(ik), intent(in) :: a(3), b(3)
        integer(ik) :: c(3)

        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross_product

    pure integer(ik) function determinant(matrix) result(value)
        integer(ik), intent(in) :: matrix(3,3)

        value = dot_product(matrix(:,1), cross_product(matrix(:,2), matrix(:,3)))
    end function determinant

    pure function primitive_direction(vector) result(direction)
        integer(ik), intent(in) :: vector(3)
        integer(ik) :: direction(3), divisor
        integer :: i

        divisor = gcd(gcd(vector(1), vector(2)), vector(3))
        direction = vector
        if (divisor == 0_ik) return
        direction = direction / divisor
        do i = 1, 3
            if (direction(i) == 0_ik) cycle
            if (direction(i) < 0_ik) direction = -direction
            exit
        end do
    end function primitive_direction
end module iso_exact
