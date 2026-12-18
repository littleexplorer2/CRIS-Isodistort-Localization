program iso_subgroup
    use iso_fortran_env, only: error_unit, input_unit, output_unit, iostat_end, iostat_eor
    use iso_exact, only: ik
    use hall_catalog_data, only: hall_serial, hall_offset, hall_operations, shifts_denominator
    use irrep_catalog, only: parent_group, gamma_rep, load_parent, load_gamma
    use phase_lattice, only: rational_wave, translation_lattice, translation_kernel
    use subgroups, only: subgroup_class, gamma_subgroups, rational_subgroups
    use standard_identification, only: standard_setting, identify_setting, setting_found, invalid_geometry
    implicit none
    character(2048) :: buffer
    character(:), allocatable :: line
    character(32) :: irrep
    type(rational_wave) :: wave
    integer(ik) :: parent_read
    integer :: ios, characters, parent_number, queries
    logical :: given_k, valid, field

    field = .false.
    parent_number = 0
    queries = 0
    irrep = ''
    given_k = .false.
    do
        read(input_unit, '(a)', advance='no', iostat=ios, size=characters) buffer
        if (ios == iostat_end .and. characters == 0) exit
        if (ios == 0) call fail('command exceeds the input line limit')
        if (ios /= iostat_eor .and. ios /= iostat_end) call fail('could not read input')
        line = normalized(buffer(:characters))
        select case (line)
        case ('')
            cycle
        case ('QUIT')
            exit
        case ('DISPLAY ISOTROPY', 'DISPLAY DOMAINS')
            call display_subgroups(line == 'DISPLAY DOMAINS')
            queries = queries + 1
        case ('PAGE NOBREAK', 'SCREEN 132', 'LABEL ELEMENT INTERNATIONAL', 'LABEL VECTOR CONVENTIONAL', &
              'SHOW SUBGROUP', 'SHOW DIRECTION', 'SHOW DIRECTION VECTOR', 'SHOW BASIS', 'SHOW ORIGIN', &
              'SHOW SIZE', 'SHOW INDEX', 'SHOW ELEMENTS')
            ! The structured output below always includes the full lattice and affine operators.
            cycle
        case default
            if (index(line, 'VALUE PARENT ') == 1) then
                call integer_token(line(14:), parent_read, valid)
                if (.not. valid) call fail('VALUE PARENT expects one space-group number')
                parent_number = int(parent_read)
                irrep = ''
                field = .false.
                given_k = .false.
            else if (index(line, 'VALUE IRREP ') == 1 .or. index(line, 'VALUE FIELD ') == 1) then
                field = index(line, 'VALUE FIELD ') == 1
                if (index(line(13:), ' ') /= 0) call fail('only one irrep is accepted')
                if (len(line(13:)) > len(irrep)) call fail('irrep label is too long')
                irrep = line(13:)
                given_k = .false.
            else if (index(line, 'VALUE KVALUE ') == 1) then
                call wave_tokens(line(14:), wave, valid)
                if (.not. valid) call fail('VALUE KVALUE expects 3 followed by three comma-separated rational values')
                given_k = .true.
            else
                call fail('unsupported command: ' // line)
            end if
        end select
    end do
    if (queries == 0) call fail('no supported DISPLAY command')

contains
    subroutine fail(message)
        character(*), intent(in) :: message

        write(error_unit, '(a)') 'ERROR: ' // message
        stop 2
    end subroutine fail

    function normalized(text) result(result)
        character(*), intent(in) :: text
        character(:), allocatable :: result
        character(len(text)) :: scratch
        character :: next
        integer :: i, cursor, ascii

        cursor = 0
        do i = 1, len_trim(text)
            next = text(i:i)
            if (next == achar(9) .or. next == achar(13)) next = ' '
            if (next == ' ') then
                if (cursor == 0) cycle
                if (scratch(cursor:cursor) == ' ') cycle
            end if
            ascii = iachar(next)
            if (ascii >= iachar('a') .and. ascii <= iachar('z')) next = achar(ascii - 32)
            cursor = cursor + 1
            scratch(cursor:cursor) = next
        end do
        result = trim(scratch(:cursor))
    end function normalized

    subroutine integer_token(token, value, ok)
        character(*), intent(in) :: token
        integer(ik), intent(out) :: value
        logical, intent(out) :: ok
        character(:), allocatable :: text
        integer :: first, parse_status

        ok = .false.
        value = 0_ik
        text = trim(adjustl(token))
        if (len(text) == 0) return
        first = 1
        if (text(1:1) == '-' .or. text(1:1) == '+') first = 2
        if (len(text) < first) return
        if (verify(text(first:), '0123456789') /= 0) return
        read(text, *, iostat=parse_status) value
        if (parse_status /= 0) return
        ok = value >= -1000000000_ik .and. value <= 1000000000_ik
    end subroutine integer_token

    subroutine wave_tokens(text, result, ok)
        character(*), intent(in) :: text
        type(rational_wave), intent(out) :: result
        logical, intent(out) :: ok
        character(:), allocatable :: rest, component
        integer(ik) :: dimension
        integer :: comma, slash, i

        ok = .false.
        comma = index(text, ',')
        if (comma == 0) return
        call integer_token(text(:comma-1), dimension, ok)
        if (.not. ok .or. dimension /= 3_ik) then
            ok = .false.
            return
        end if
        ok = .false.
        rest = text(comma+1:)
        do i = 1, 3
            comma = index(rest, ',')
            if (i < 3) then
                if (comma == 0) return
                component = rest(:comma-1)
                rest = rest(comma+1:)
            else
                if (comma /= 0) return
                component = rest
            end if
            slash = index(component, '/')
            if (slash == 0) then
                call integer_token(component, result%numerator(i), ok)
            else
                call integer_token(component(:slash-1), result%numerator(i), ok)
                if (.not. ok) return
                call integer_token(component(slash+1:), result%denominator(i), ok)
            end if
            if (.not. ok .or. result%denominator(i) <= 0_ik) then
                ok = .false.
                return
            end if
            ! A syntactically valid early field is insufficient if later fields are missing.
            ok = .false.
        end do
        ok = .true.
    end subroutine wave_tokens

    subroutine print_field(parent, groups, domains)
        logical, intent(in) :: domains
        type(parent_group), intent(in) :: parent
        type(subgroup_class), intent(in) :: groups(:)
        integer :: i, j, k, n, first, last, rotation_count, normalizer

        first = hall_offset(parent_number)
        last = hall_offset(parent_number+1)-1
        rotation_count = size(parent%rotation,3)
        if (domains) then
            write(output_unit, '(a)') 'ISO-DOMAINS 1'
        else
            write(output_unit, '(a)') 'ISO-FIELD 1'
        end if
        write(output_unit, '(a,2(1x,i0))') 'PARENT_HALL', parent_number, hall_serial(parent_number)
        write(output_unit, '(a,1x,a)') 'FIELD', trim(irrep)
        write(output_unit, '(a,1x,i0)') 'TRANSLATION_DENOMINATOR', shifts_denominator
        do i = 1, size(groups)
            n = size(groups(i)%operators)
            write(output_unit, '(a,3(1x,i0))') 'GROUP', groups(i)%fixed_dimension, n*(last-first+1)/rotation_count, &
                rotation_count/n
            if (domains) then
                ! All Gamma translations lie in H. The index [G:H] counts
                ! states; [G:N(H)] counts distinct conjugate stabilizers.
                normalizer = groups(i)%normalizer_order
                if (normalizer < n) error stop 'normalizer smaller than subgroup'
                if (mod(normalizer,n) /= 0 .or. mod(rotation_count,normalizer) /= 0) &
                    error stop 'invalid domain index factorization'
                write(output_unit, '(a,3(1x,i0))') 'DOMAIN_COUNTS', rotation_count/n, &
                    rotation_count/normalizer, normalizer/n
            end if
            ! Full preimage in the space group, modulo the conventional integer translations.
            do j = first, last
                do k = 1, n
                    if (.not. all(reshape(hall_operations(1:9,j), [3,3]) == groups(i)%operators(k)%rotation)) cycle
                    write(output_unit, '(a,12(1x,i0))') 'OP', hall_operations(:,j)
                    exit
                end do
            end do
            write(output_unit, '(a)') 'END_GROUP'
        end do
        write(output_unit, '(a)') 'END_QUERY'
    end subroutine print_field

    subroutine display_subgroups(domains)
        logical, intent(in) :: domains
        type(parent_group) :: parent
        type(gamma_rep) :: rep
        type(translation_lattice) :: lattice
        type(subgroup_class), allocatable :: groups(:)
        type(standard_setting), allocatable :: settings(:)
        integer :: status, i, j
        integer(ik) :: group_index

        call load_parent(parent_number, parent, status)
        if (status /= 0) call fail('parent must be an international space-group number from 1 to 230')
        if (domains .and. .not. field) call fail('DISPLAY DOMAINS requires a homogeneous FIELD')
        if (field) then
            if (given_k) call fail('a homogeneous FIELD requires Gamma and no KVALUE')
            call load_gamma(parent_number, irrep, parent, rep, status, field)
            if (status /= 0) call fail('FIELD must be SCALAR, PSEUDOSCALAR, POLAR or AXIAL')
            call gamma_subgroups(parent, rep, groups)
            call print_field(parent, groups, domains)
            return
        end if
        if (.not. any(parent_number == [1,2,221])) call fail('supported IRREP parent groups are 1, 2 and 221')
        select case (irrep)
        case ('LOCAL_ORDER2', 'LOCAL_ORDER2+', 'LOCAL_ORDER2-')
            if (.not. given_k) call fail('an order-two character requires VALUE KVALUE')
            if (.not. ((parent_number == 1 .and. irrep == 'LOCAL_ORDER2') .or. &
                       (parent_number == 2 .and. (irrep == 'LOCAL_ORDER2+' .or. irrep == 'LOCAL_ORDER2-')))) then
                call fail('order-two inversion parity is required only for P-1')
            end if
            call translation_kernel(wave, lattice, status)
            if (status /= 0 .or. lattice%index /= 2_ik) call fail('expected an exact order-two translation character')
            call rational_subgroups(parent, lattice, groups, inversion_odd=irrep == 'LOCAL_ORDER2-')
        case ('GP1', 'GP1GQ1')
            if (.not. given_k) call fail('a general k irrep requires VALUE KVALUE 3 with rational components')
            if (.not. ((parent_number == 1 .and. irrep == 'GP1GQ1') .or. &
                       (parent_number == 2 .and. irrep == 'GP1'))) then
                call fail('general k expects GP1GQ1 for P1 or GP1 for P-1')
            end if
            call translation_kernel(wave, lattice, status)
            if (status /= 0) call fail('reduced common denominator must be at most 4096')
            if (lattice%index < 3_ik) call fail('GP1 requires a generic character of order at least three')
            call rational_subgroups(parent, lattice, groups)
        case default
            if (given_k) call fail('a Gamma irrep does not accept VALUE KVALUE in this implementation')
            call load_gamma(parent_number, irrep, parent, rep, status, field)
            if (status /= 0) call fail('irrep is outside the implemented range for this parent')
            call gamma_subgroups(parent, rep, groups)
        end select

        allocate(settings(size(groups)))
        do i = 1, size(groups)
            call identify_setting(lattice%basis, groups(i)%operators, settings(i), status)
            if (status == invalid_geometry) call fail('subgroup does not provide a valid primitive-lattice operation set')
            if (status /= setting_found) call fail('no exact positive-basis Hall certificate within the search bound')
        end do

        write(output_unit, '(a)') 'ISO-SUBGROUP 2'
        write(output_unit, '(a,1x,i0)') 'PARENT', parent_number
        write(output_unit, '(a,1x,a)') 'IRREP', trim(irrep)
        write(output_unit, '(a,1x,i0)') 'TRANSLATION_INDEX', lattice%index
        write(output_unit, '(a,9(1x,i0))') 'BASIS', lattice%basis
        do i = 1, size(groups)
            group_index = lattice%index * size(parent%rotation,3) / size(groups(i)%operators)
            write(output_unit, '(a,3(1x,i0))') 'GROUP', groups(i)%fixed_dimension, size(groups(i)%operators), group_index
            write(output_unit, '(a,2(1x,i0),1x,a)') 'STD', settings(i)%number, settings(i)%hall_number, &
                trim(settings(i)%international)
            write(output_unit, '(a,1x,a)') 'STD_HALL', trim(settings(i)%hall)
            if (len_trim(settings(i)%choice) > 0) then
                write(output_unit, '(a,1x,a)') 'STD_CHOICE', trim(settings(i)%choice)
            else
                write(output_unit, '(a)') 'STD_CHOICE -'
            end if
            write(output_unit, '(a,9(1x,i0))') 'STD_BASIS', settings(i)%basis
            write(output_unit, '(a,4(1x,i0))') 'STD_ORIGIN', settings(i)%origin_numerator, &
                settings(i)%origin_denominator
            do j = 1, size(groups(i)%operators)
                write(output_unit, '(a,12(1x,i0))') 'OP', groups(i)%operators(j)%rotation, &
                    groups(i)%operators(j)%translation
            end do
            write(output_unit, '(a)') 'END_GROUP'
        end do
        write(output_unit, '(a)') 'END_QUERY'
    end subroutine display_subgroups
end program iso_subgroup
