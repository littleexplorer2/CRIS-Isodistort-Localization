module subgroups
    use iso_exact, only: ik, identity, primitive_direction, cross_product, gcd
    use irrep_catalog, only: parent_group, gamma_rep, rotation_index
    use phase_lattice, only: translation_lattice
    implicit none
    private

    type, public :: affine_op
        integer(ik) :: rotation(3,3) = identity
        integer(ik) :: translation(3) = 0_ik
    end type affine_op

    type, public :: subgroup_class
        integer :: fixed_dimension = 0
        integer :: normalizer_order = 0
        type(affine_op), allocatable :: operators(:)
    end type subgroup_class

    type :: subspace
        integer :: dimension
        ! For a plane this is its normal; for a line it is its spanning direction.
        integer(ik) :: direction(3)
    end type subspace
    public :: gamma_subgroups, rational_subgroups

contains
    pure subroutine impose(space, constraint)
        type(subspace), intent(inout) :: space
        integer(ik), intent(in) :: constraint(3)
        integer(ik) :: axis(3)

        if (all(constraint == 0_ik)) return
        select case (space%dimension)
        case (3)
            space = subspace(2, primitive_direction(constraint))
        case (2)
            axis = cross_product(space%direction, constraint)
            if (any(axis /= 0_ik)) space = subspace(1, primitive_direction(axis))
        case (1)
            if (dot_product(space%direction, constraint) /= 0_ik) space = subspace(0, [0_ik,0_ik,0_ik])
        end select
    end subroutine impose

    pure function restrict_by(space, operator) result(intersection)
        type(subspace), intent(in) :: space
        integer(ik), intent(in) :: operator(3,3)
        type(subspace) :: intersection
        integer(ik) :: difference(3,3), constraint(3)
        integer :: row

        intersection = space
        difference = operator - identity
        do row = 1, 3
            constraint = difference(row,:)
            call impose(intersection, constraint)
        end do
    end function restrict_by

    pure logical function equal_space(a, b)
        type(subspace), intent(in) :: a, b

        equal_space = a%dimension == b%dimension .and. all(a%direction == b%direction)
    end function equal_space

    pure logical function contains_space(spaces, candidate)
        type(subspace), intent(in) :: spaces(:), candidate
        integer :: i

        contains_space = .true.
        do i = 1, size(spaces)
            if (equal_space(spaces(i), candidate)) return
        end do
        contains_space = .false.
    end function contains_space

    subroutine conjugation_table(parent, table)
        type(parent_group), intent(in) :: parent
        integer, allocatable, intent(out) :: table(:,:)
        integer :: g, h, count, inverse_index

        count = size(parent%rotation,3)
        allocate(table(count,count))
        do g = 1, count
            ! In a nonorthogonal fractional frame R^-1 generally differs from R^T.
            do inverse_index = 1, count
                if (all(matmul(parent%rotation(:,:,g), parent%rotation(:,:,inverse_index)) == identity)) exit
            end do
            if (inverse_index > count) error stop 'missing inverse in point group'
            do h = 1, count
                table(g,h) = rotation_index(parent, matmul(matmul(parent%rotation(:,:,g), &
                    parent%rotation(:,:,h)), parent%rotation(:,:,inverse_index)))
                if (table(g,h) == 0) error stop 'parent point operations do not close'
            end do
        end do
    end subroutine conjugation_table

    pure subroutine conjugacy_data(mask, conjugates, canonical, normalizer_order)
        integer(ik), intent(in) :: mask
        integer(ik), intent(out) :: canonical
        integer, intent(out) :: normalizer_order
        integer, intent(in) :: conjugates(:,:)
        integer(ik) :: image
        integer :: g, h

        canonical = mask
        normalizer_order = 0
        do g = 1, size(conjugates,1)
            image = 0_ik
            do h = 1, size(conjugates,2)
                if (btest(mask, h-1)) image = ibset(image, conjugates(g,h)-1)
            end do
            canonical = min(canonical, image)
            if (image == mask) normalizer_order = normalizer_order + 1
        end do
    end subroutine conjugacy_data

    subroutine gamma_subgroups(parent, rep, groups)
        type(parent_group), intent(in) :: parent
        type(gamma_rep), intent(in) :: rep
        type(subgroup_class), allocatable, intent(out) :: groups(:)
        type(subspace), allocatable :: spaces(:)
        type(subspace) :: candidate, seed
        type(subgroup_class) :: group
        integer, allocatable :: conjugates(:,:)
        integer(ik), allocatable :: seen(:)
        integer(ik) :: mask, canonical
        integer :: next, g, entry

        seed = subspace(3, [0_ik,0_ik,0_ik])
        if (rep%dimension == 1) seed = subspace(1, [1_ik,0_ik,0_ik])
        spaces = [seed]
        allocate(groups(0), seen(0))
        call conjugation_table(parent, conjugates)

        next = 1
        do while (next <= size(spaces))
            mask = 0_ik
            do g = 1, size(rep%matrix,3)
                candidate = restrict_by(spaces(next), rep%matrix(:,:,g))
                if (equal_space(candidate, spaces(next))) then
                    mask = ibset(mask, g-1)
                else if (candidate%dimension /= 0) then
                    if (.not. contains_space(spaces, candidate)) spaces = [spaces, candidate]
                end if
            end do

            call conjugacy_data(mask, conjugates, canonical, group%normalizer_order)
            if (.not. any(seen == canonical)) then
                group%fixed_dimension = spaces(next)%dimension
                allocate(group%operators(popcnt(mask)))
                entry = 0
                do g = 1, size(rep%matrix,3)
                    if (.not. btest(mask, g-1)) cycle
                    entry = entry + 1
                    group%operators(entry)%rotation = parent%rotation(:,:,g)
                end do
                groups = [groups, group]
                seen = [seen, canonical]
                deallocate(group%operators)
            end if
            next = next + 1
        end do
    end subroutine gamma_subgroups

    subroutine rational_subgroups(parent, lattice, groups, inversion_odd)
        type(parent_group), intent(in) :: parent
        type(translation_lattice), intent(in) :: lattice
        type(subgroup_class), allocatable, intent(out) :: groups(:)
        logical, optional, intent(in) :: inversion_odd
        integer :: axis, axes, order

        order = size(parent%rotation,3)
        if (lattice%index == 2_ik) then
            ! A self-conjugate nontrivial translation character is real.
            ! For inversion parity epsilon, a lift (-I|u) fixes a nonzero
            ! amplitude exactly when chi(u) = epsilon in the chosen origin.
            if (.not. present(inversion_odd)) error stop 'missing order-two character'
            if (order /= 1 .and. order /= 2) error stop 'unsupported point group for order-two character'
            allocate(groups(1))
            groups(1)%fixed_dimension = 1
            allocate(groups(1)%operators(order))
            if (order == 2) then
                groups(1)%operators(2)%rotation = -identity
                if (inversion_odd) groups(1)%operators(2)%translation = lattice%unit_phase_shift
            end if
            return
        end if
        if (present(inversion_odd) .or. lattice%index < 3_ik) error stop 'invalid generic character'
        axes = 0
        if (order == 2) axes = int(gcd(2_ik, lattice%index))
        allocate(groups(1+axes))
        ! Each reflection fixes a line. Translations change its phase residue by even steps.
        do axis = 1, axes
            groups(axis)%fixed_dimension = 1
            allocate(groups(axis)%operators(2))
            groups(axis)%operators(2)%rotation = -identity
            groups(axis)%operators(2)%translation = (axis-1) * lattice%unit_phase_shift
        end do
        ! A generic nonzero order parameter on the full real plane has translation symmetry.
        groups(axes+1)%fixed_dimension = 2
        allocate(groups(axes+1)%operators(1))
    end subroutine rational_subgroups
end module subgroups
