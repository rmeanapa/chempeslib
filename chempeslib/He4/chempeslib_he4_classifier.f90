!> @brief Classify He4 geometries into the published 2023 Gaussian-process partitions.
module chempeslib_he4_classifier
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: classify

    contains

    !> @brief Classify and canonically permute a four-helium geometry for the released GP partition.
    pure subroutine classify( coords, lr, geom, set, coords_new, rab )
        implicit none
        real(wp), parameter   :: minimum_distance = 3.0_wp, maximum_distance = 7.0_wp
        real(wp), intent(in)  :: coords(3,4)
        logical, intent(out)  :: lr
        integer, intent(out)  :: geom, set
        real(wp), intent(out) :: coords_new(3,4)
        real(wp), intent(out) :: rab(4,4)
        integer               :: i, j, i1, j1, i2, j2, i3, j3, freq(4), zero, two, three
        real(wp)              :: r1, r2, r3, p6
        lr         = .false.
        geom       = 1
        coords_new = coords
        r1         = -1.0_wp
        r2         = -1.0_wp
        r3         = -1.0_wp
        i1         = 1
        j1         = 2
        i2         = 1
        j2         = 2
        i3         = 1
        j3         = 2
        rab        = 0
        p6         = 1
        do i=1, 3
            do j=i+1, 4
                rab(i,j) = norm2(coords(:,i)-coords(:,j))
                rab(j,i) = norm2(coords(:,i)-coords(:,j))
                p6       = p6*rab(i,j)/minimum_distance
                if( rab(i,j) < r1 .or. r1 < 0.0_wp )then
                    r3 = r2
                    i3 = i2
                    j3 = j2
                    r2 = r1
                    i2 = i1
                    j2 = j1
                    r1 = rab(i,j)
                    i1 = i
                    j1 = j
                elseif( rab(i,j) < r2 .or. r2 < 0.0_wp )then
                    r3 = r2
                    i3 = i2
                    j3 = j2
                    r2 = rab(i,j)
                    i2 = i
                    j2 = j
                elseif( rab(i,j) < r3 .or. r3 < 0.0_wp )then
                    r3 = rab(i,j)
                    i3 = i
                    j3 = j
                endif
            enddo
        enddo
        if( r1 < minimum_distance )then
            lr   = .false.
            geom = 0
            return
        endif
        if( r1 > maximum_distance )then
            lr   = .true.
            geom = 1111
            return
        endif
        if( r2 > maximum_distance )then
            lr   = .true.
            geom = 211
            if( i1 .ne. 1 ) call swap(coords_new, rab, i1, 1)
            if( j1 .ne. 2 ) call swap(coords_new, rab, j1, 2)
            return
        endif
        if( r3 > maximum_distance )then
            if( i1 .ne. i2.and.i1 .ne. j2.and.i2 .ne. j1.and.j2 .ne. j1 )then
                lr   = .true.
                geom = 22
                if( i1 .ne. 1 ) call swap(coords_new, rab, i1, 1)
                if( j1 .ne. 2 ) call swap(coords_new, rab, j1, 2)
                return
            endif
        endif
        set      = int(log(p6)/log(2.0_wp))+1
        set      = max(set, 1)
        set      = min(set, 9)
        freq     = 0
        freq(i1) = freq(i1)+1
        freq(i2) = freq(i2)+1
        freq(i3) = freq(i3)+1
        freq(j1) = freq(j1)+1
        freq(j2) = freq(j2)+1
        freq(j3) = freq(j3)+1
        zero     = 0
        three    = 0
        do i=1, 4
            if( freq(i) .eq. 3 ) three=i
            if( freq(i) .eq. 0 ) zero=i
        enddo
        if( three .ne. 0 )then
            if( r3 <= maximum_distance )then
                lr   = .false.
                geom = 1
                if( three .ne. 1 ) call swap(coords_new, rab, three, 1)
                if( rab(1,2) .gt. rab(1,3) ) call swap(coords_new, rab, 2, 3)
                if( rab(1,2) .gt. rab(1,4) ) call swap(coords_new, rab, 2, 4)
                if( rab(1,3) .gt. rab(1,4) ) call swap(coords_new, rab, 3, 4)
                return
            else
                lr = .true.
            endif
        endif
        if( zero .ne. 0.and.(.not.lr) )then
            if( zero .ne. 4 ) call swap(coords_new, rab, zero, 4)
            if( rab(1,4) > maximum_distance .and. rab(2,4) > maximum_distance .and. &
                & rab(3,4) > maximum_distance )then
            lr = .true.
        else
            lr = .false.
            if( set .gt. 3 )then
                geom = 3
                if( rab(3,4) .gt. rab(1,4) ) call swap(coords_new, rab, 1, 3)
                if( rab(3,4) .gt. rab(2,4) ) call swap(coords_new, rab, 2, 3)
            else
                geom = 1
                if( rab(1,2) .gt. rab(1,3) ) call swap(coords_new, rab, 2, 3)
                if( rab(1,2) .gt. rab(2,3) ) call swap(coords_new, rab, 1, 3)
            endif
            if( rab(1,3) .gt. rab(2,3) ) call swap(coords_new, rab, 1, 2)
            return
        endif
        endif
        if( .not.lr )then
            freq     = 0
            freq(i1) = freq(i1)+1
            freq(i2) = freq(i2)+1
            freq(j1) = freq(j1)+1
            freq(j2) = freq(j2)+1
            if( maxval(freq) .eq. 1 )then
                if( r3 > maximum_distance )then
                    lr = .true.
                else
                    lr = .false.
                    if( set .gt. 3 ) geom=4
                    if( i1 .ne. 1 ) call swap(coords_new, rab, 1, i1)
                    if( j1 .ne. 2 ) call swap(coords_new, rab, 2, j1)
                    if( min(rab(2,3), rab(2,4)) .lt. min(rab(1,3), rab(1,4)) ) &
                        call swap(coords_new, rab, 1, 2)
                    if( rab(1,4) .lt. rab(1,3) ) call swap(coords_new, rab, 3, 4)
                    return
                endif
            else
                two = minloc(freq, 1)
                if( two .ne. 4 ) call swap(coords_new, rab, two, 4)
                if( rab(1,4) > maximum_distance .and. rab(2,4) > maximum_distance .and. &
                    & rab(3,4) > maximum_distance )then
                lr = .true.
            else
                lr = .false.
                if( set .gt. 3 )then
                    geom = 2
                    if( rab(3,4) .gt. rab(1,4) ) call swap(coords_new, rab, 1, 3)
                    if( rab(3,4) .gt. rab(2,4) ) call swap(coords_new, rab, 2, 3)
                else
                    geom = 1
                    if( rab(1,2) .gt. rab(1,3) ) call swap(coords_new, rab, 2, 3)
                    if( rab(1,2) .gt. rab(2,3) ) call swap(coords_new, rab, 1, 3)
                endif
                if( rab(1,3) .gt. rab(2,3) ) call swap(coords_new, rab, 1, 2)
                return
            endif
        endif
        endif
        coords_new = coords
        geom       = 31
        freq       = 0
        freq(i1)   = freq(i1)+1
        freq(i2)   = freq(i2)+1
        freq(j1)   = freq(j1)+1
        freq(j2)   = freq(j2)+1
        zero       = minloc(freq, 1)
        if( zero .ne. 4 ) call swap(coords_new, rab, zero, 4)
        if( rab(1,2) .gt. rab(1,3) ) call swap(coords_new, rab, 2, 3)
        if( rab(1,2) .gt. rab(2,3) ) call swap(coords_new, rab, 1, 3)
        if( rab(1,3) .gt. rab(2,3) ) call swap(coords_new, rab, 1, 2)
    end subroutine classify

    !> @brief Swap two atoms and their distance-matrix rows and columns.
    pure subroutine swap( c, r, k, l )
        implicit none
        real(wp), intent(inout) :: c(3,4), r(4,4)
        integer, intent(in)     :: k, l
        real(wp)                :: temp(4)
        if( k .eq. l ) return
        temp(1:3) = c(1:3,k)
        c(1:3,k)  = c(1:3,l)
        c(1:3,l)  = temp(1:3)
        temp(:)   = r(:,k)
        r(:,k)    = r(:,l)
        r(:,l)    = temp(:)
        temp(:)   = r(k,:)
        r(k,:)    = r(l,:)
        r(l,:)    = temp(:)
    end subroutine swap
end module chempeslib_he4_classifier
