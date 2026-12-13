module phase_lattice
    use iso_exact, only: ik, gcd, bezout, identity
    implicit none
    private
    ! With n and D bounded by 4096, the two Euclidean column updates fit int64.
    integer(ik), parameter, public :: max_denominator = 4096_ik

    type, public :: rational_wave
        integer(ik) :: numerator(3) = 0_ik
        integer(ik) :: denominator(3) = 1_ik
    end type rational_wave

    type, public :: translation_lattice
        integer(ik) :: basis(3,3) = identity
        integer(ik) :: index = 1_ik
        integer(ik) :: unit_phase_shift(3) = 0_ik
    end type translation_lattice
    public :: translation_kernel

contains
    subroutine translation_kernel(wave, result, status)
        type(rational_wave), intent(in) :: wave
        type(translation_lattice), intent(out) :: result
        integer, intent(out) :: status
        integer(ik) :: d, reduced_d(3), reduced_n(3), n(3), u(3,3)
        integer(ik) :: common, factor, a, b, x, y, first(3), column(3)
        integer :: i

        status = 1
        if (any(wave%denominator <= 0_ik)) return
        d = 1_ik
        do i = 1, 3
            common = gcd(wave%numerator(i), wave%denominator(i))
            reduced_n(i) = wave%numerator(i) / common
            reduced_d(i) = wave%denominator(i) / common
            factor = reduced_d(i) / gcd(d, reduced_d(i))
            if (factor > max_denominator / d) return
            d = d * factor
        end do

        ! The character of translations is invariant under reciprocal lattice shifts of k.
        n = modulo(reduced_n, reduced_d) * (d / reduced_d)
        u = identity
        do i = 2, 3
            a = n(1)
            b = n(i)
            if (b == 0_ik) cycle
            call bezout(a, b, common, x, y)
            first = u(:,1)
            column = u(:,i)
            u(:,1) = x * first + y * column
            u(:,i) = -(b / common) * first + (a / common) * column
            n(1) = common
            n(i) = 0_ik
        end do
        ! n_initial * U = (g,0,0). A multiple of the first column spans the phase kernel.
        call bezout(n(1), d, common, x, y)
        result%index = d / common
        result%basis = u
        result%basis(:,1) = result%basis(:,1) * result%index
        result%unit_phase_shift = x * u(:,1)
        status = 0
    end subroutine translation_kernel
end module phase_lattice
