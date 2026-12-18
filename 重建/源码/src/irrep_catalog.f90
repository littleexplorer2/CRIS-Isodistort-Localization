module irrep_catalog
    use iso_exact, only: ik, identity, determinant
    use hall_catalog_data, only: hall_offset, hall_operations, hall_serial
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
        integer :: i, j, n
        integer(ik) :: rotations(3,3,48), r(3,3)

        status = 1
        if (number < 1 .or. number > size(hall_serial)) return
        ! At Gamma the kernel contains all parent translations. Deduplicate
        ! the point parts but keep the full Hall cosets for FIELD output.
        n = 0
        do i = hall_offset(number), hall_offset(number+1)-1
            r = reshape(int(hall_operations(1:9,i),ik), [3,3])
            do j = 1, n
                if (all(r == rotations(:,:,j))) exit
            end do
            if (j <= n) cycle
            if (n == size(rotations,3)) return
            n = n + 1
            rotations(:,:,n) = r
        end do
        if (n == 0) return
        parent%rotation = rotations(:,:,:n)
        status = 0
    end subroutine load_parent

    subroutine load_gamma(number, label, parent, rep, status, field)
        integer, intent(in) :: number
        character(*), intent(in) :: label
        logical, intent(in) :: field
        type(parent_group), intent(in) :: parent
        type(gamma_rep), intent(out) :: rep
        integer, intent(out) :: status
        integer :: choice, g
        integer(ik) :: rotation(3,3)

        choice = 0
        if (field) then
            select case (label)
            case ('SCALAR')
                choice = trivial
            case ('PSEUDOSCALAR')
                choice = odd_inversion
            case ('POLAR')
                choice = polar
            case ('AXIAL')
                choice = axial
            end select
        else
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
        end if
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
