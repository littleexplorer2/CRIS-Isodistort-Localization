module irrep_catalog
    use iso_exact, only: ik, identity, determinant
    implicit none
    private
    integer, parameter :: trivial = 1, odd_inversion = 2, polar = 3, axial = 4

    type, public :: parent_group
        integer(ik), allocatable :: rotation(:,:,:)
    end type parent_group

    type, public :: gamma_rep
        integer :: dimension = 0
        integer(ik), allocatable :: matrix(:,:,:)
    end type gamma_rep

    public :: load_parent, load_gamma, rotation_index

contains
    subroutine load_parent(number, parent, status)
        integer, intent(in) :: number
        type(parent_group), intent(out) :: parent
        integer, intent(out) :: status
        integer :: i, j, k, sx, sy, sz, entry

        status = 0
        select case (number)
        case (1)
            allocate(parent%rotation(3,3,1))
            parent%rotation(:,:,1) = identity
        case (2)
            allocate(parent%rotation(3,3,2))
            parent%rotation(:,:,1) = identity
            parent%rotation(:,:,2) = -identity
        case (221)
            ! O_h in the primitive cubic parent axes comprises the signed permutations.
            allocate(parent%rotation(3,3,48))
            parent%rotation = 0_ik
            entry = 0
            do i = 1, 3
                do j = 1, 3
                    if (i == j) cycle
                    k = 6 - i - j
                    do sx = 1, -1, -2
                        do sy = 1, -1, -2
                            do sz = 1, -1, -2
                                entry = entry + 1
                                parent%rotation(i,1,entry) = int(sx, ik)
                                parent%rotation(j,2,entry) = int(sy, ik)
                                parent%rotation(k,3,entry) = int(sz, ik)
                            end do
                        end do
                    end do
                end do
            end do
        case default
            status = 1
        end select
    end subroutine load_parent

    subroutine load_gamma(number, label, parent, rep, status)
        integer, intent(in) :: number
        character(*), intent(in) :: label
        type(parent_group), intent(in) :: parent
        type(gamma_rep), intent(out) :: rep
        integer, intent(out) :: status
        integer :: choice, g
        integer(ik) :: rotation(3,3)

        choice = 0
        select case (number)
        case (1)
            if (label == 'GM1') choice = trivial
        case (2)
            if (label == 'GM1+') choice = trivial
            if (label == 'GM1-') choice = odd_inversion
        case (221)
            if (label == 'GM1+') choice = trivial
            if (label == 'GM4-') choice = polar
            if (label == 'GM4+') choice = axial
        end select
        status = 0
        if (choice == 0) then
            status = 1
            return
        end if

        ! Embed one-dimensional representations along e1; leave the two unused axes fixed.
        rep%dimension = 1
        if (choice == polar .or. choice == axial) rep%dimension = 3
        allocate(rep%matrix(3,3,size(parent%rotation,3)))
        do g = 1, size(parent%rotation,3)
            rotation = parent%rotation(:,:,g)
            select case (choice)
            case (trivial)
                rep%matrix(:,:,g) = identity
            case (odd_inversion)
                rep%matrix(:,:,g) = identity
                rep%matrix(1,1,g) = determinant(rotation)
            case (polar)
                rep%matrix(:,:,g) = rotation
            case (axial)
                rep%matrix(:,:,g) = determinant(rotation) * rotation
            end select
        end do
    end subroutine load_gamma

    pure integer function rotation_index(parent, matrix) result(index)
        type(parent_group), intent(in) :: parent
        integer(ik), intent(in) :: matrix(3,3)
        integer :: g

        index = 0
        do g = 1, size(parent%rotation,3)
            if (all(parent%rotation(:,:,g) == matrix)) then
                index = g
                return
            end if
        end do
    end function rotation_index
end module irrep_catalog
