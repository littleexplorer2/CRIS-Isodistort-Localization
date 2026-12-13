program test_settings
    use iso_exact, only: ik
    use setting_math, only: wk, identity_w, determinant_w, solve_mod_one, solved, inconsistent
    use standard_identification, only: standard_setting, identify_setting, setting_found, invalid_geometry
    use subgroups, only: affine_op
    implicit none
    integer(ik), parameter :: identity(3,3) = int(identity_w,ik)
    integer(ik), parameter :: twofold(3,3) = reshape( &
        [-1_ik,0_ik,0_ik,0_ik,1_ik,0_ik,0_ik,0_ik,-1_ik],[3,3])
    integer(ik), parameter :: mirror(3,3) = -twofold
    integer(ik) :: basis(3,3)
    type(affine_op) :: operations(2)
    type(standard_setting) :: setting
    integer :: status
    integer(wk) :: matrix(4,3), rhs(4), origin(3), denominator

    operations(1) = affine_op(identity,[0_ik,0_ik,0_ik])
    basis = identity
    basis(2,2) = 2_ik
    operations(2) = affine_op(twofold,[0_ik,0_ik,0_ik])
    call require_type(3)
    operations(2)%translation = [0_ik,1_ik,0_ik]
    call require_type(4)
    operations(2)%translation = [1_ik,1_ik,1_ik]
    call require_type(4)
    ! P21 in the b-unique setting has the half-b screw component.
    origin = 2_wk*setting%origin_denominator*int(operations(2)%translation,wk) &
           - 2_wk*matmul(identity_w-int(twofold,wk),setting%origin_numerator) &
           - setting%origin_denominator*setting%basis(:,2)
    if (any(modulo(origin, 2_wk*setting%origin_denominator*[1_wk,2_wk,1_wk]) /= 0_wk)) &
        error stop 'shifted P21 certificate does not map the screw to the supplied operation'
    print '(a)', 'P2/P21 and shifted screw: pass'

    basis = identity
    basis(3,3) = 2_ik
    operations(2) = affine_op(mirror,[0_ik,0_ik,0_ik])
    call require_type(6)
    operations(2)%translation = [0_ik,0_ik,1_ik]
    call require_type(7)
    print '(a)', 'Pm/Pc from a reflection and a half-cell glide: pass'

    basis = identity
    basis(1,2) = 2_ik
    operations(2) = affine_op(twofold,[0_ik,0_ik,0_ik])
    call require_type(3)
    if (any(setting%basis([1,3],2) /= 0_wk)) error stop 'P2 unique axis is incorrect'
    print '(a)', 'Twofold axis outside the unit-coefficient search: pass'

    basis = identity
    basis(1,1) = 4_ik
    operations(2) = affine_op(-identity,[1_ik,0_ik,0_ik])
    call require_type(2)
    origin = 2_wk*setting%origin_numerator - setting%origin_denominator*int(operations(2)%translation,wk)
    if (any(modulo(origin,setting%origin_denominator*[4_wk,1_wk,1_wk]) /= 0_wk)) &
        error stop 'inversion origin fails the translation quotient test'
    origin = -2_wk*setting%origin_numerator - setting%origin_denominator*int(operations(2)%translation,wk)
    if (all(modulo(origin,setting%origin_denominator*[4_wk,1_wk,1_wk]) == 0_wk)) &
        error stop 'origin sign control did not distinguish inversion cosets'
    basis(:,1) = -basis(:,1)
    call identify_setting(basis,operations,setting,status)
    if (status /= invalid_geometry .or. setting%number /= 0) error stop 'left-handed input accepted'
    print '(a)', 'Exact half-origin, rejected opposite origin and left-handed input: pass'

    matrix(1,:) = [2_wk,4_wk,6_wk]
    matrix(2,:) = [4_wk,2_wk,0_wk]
    matrix(3,:) = matrix(1,:) + matrix(2,:)
    matrix(4,:) = 0_wk
    rhs = matmul(matrix,[3_wk,1_wk,4_wk])
    call solve_mod_one(matrix,rhs,12_wk,origin,denominator,status)
    if (status /= solved .or. any(modulo(12_wk*matmul(matrix,origin)-rhs*denominator, &
                                         12_wk*denominator) /= 0_wk)) error stop 'rank-deficient solution fails'
    rhs(3) = rhs(3) + 1_wk
    call solve_mod_one(matrix,rhs,12_wk,origin,denominator,status)
    if (status /= inconsistent) error stop 'inconsistent dependent row accepted'
    matrix(4,:) = [0_wk,0_wk,1_wk]
    rhs = matmul(matrix,[5_wk,2_wk,7_wk])
    call solve_mod_one(matrix,rhs,12_wk,origin,denominator,status)
    if (status /= solved .or. any(modulo(12_wk*matmul(matrix,origin)-rhs*denominator, &
                                         12_wk*denominator) /= 0_wk)) error stop 'full-rank solution fails'
    print '(a)', 'Modular systems with full rank, free coordinates and inconsistent rows: pass'

contains
    subroutine require_type(expected)
        integer, intent(in) :: expected

        call identify_setting(basis,operations,setting,status)
        if (status /= setting_found .or. setting%number /= expected .or. determinant_w(setting%basis) <= 0_wk) then
            print *, 'expected', expected, 'obtained', setting%number, 'status', status
            error stop 'standard setting test failed'
        end if
    end subroutine require_type
end program test_settings
