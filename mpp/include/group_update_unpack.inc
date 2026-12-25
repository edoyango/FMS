!***********************************************************************
!*                             Apache License 2.0
!*
!* This file is part of the GFDL Flexible Modeling System (FMS).
!*
!* Licensed under the Apache License, Version 2.0 (the "License");
!* you may not use this file except in compliance with the License.
!* You may obtain a copy of the License at
!*
!*     http://www.apache.org/licenses/LICENSE-2.0
!*
!* FMS is distributed in the hope that it will be useful, but WITHOUT
!* WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied;
!* without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
!* PARTICULAR PURPOSE. See the License for the specific language
!* governing permissions and limitations under the License.
!***********************************************************************

!> Unpack the receive buffer of a group update: one call of the unpack kernel for each segment and
!! field. The kernels are in mpp_group_update_kernels.fh.
subroutine GROUP_UPDATE_UNPACK_ (group, buffer, buffer_start_pos, use_device_ptr)
  !$ use omp_lib, only: omp_get_max_threads
  type(mpp_group_update_type), intent(in) :: group
  MPP_TYPE_, intent(in), contiguous :: buffer(:)
  integer, intent(in) :: buffer_start_pos
  logical, intent(in) :: use_device_ptr !< unpack on the OpenMP target device

  integer :: n, nc, nchunk, ksize

  if (group%nscalar.gt.0 .and. (group%ix_s.ne.1 .or. group%iy_s.ne.2) .or. &
      group%nvector.gt.0 .and. (group%ix_v.ne.1 .or. group%iy_v.ne.2)) then
    if (use_device_ptr) call mpp_error(FATAL, "Group update: GPU offloading with generalized indices is not supported")
    call GROUP_UPDATE_UNPACK_GENERAL_ (group, buffer, buffer_start_pos)
    return
  endif

  ksize = group%ksize

  if (use_device_ptr) then
    do n = group%nunpack, 1, -1
      call unpack_segment(n, 1, ksize)
    end do
  else
    ! the levels are divided into chunks as in GROUP_UPDATE_PACK_
    nchunk = 1
    !$ if( .NOT. group%k_loop_inside ) nchunk = min(ksize, omp_get_max_threads())
    !$OMP parallel do default(shared) private(n)
    do nc = group%nunpack*nchunk, 1, -1
      n = (nc-1)/nchunk + 1
      call unpack_segment(n, mod(nc-1, nchunk)*ksize/nchunk + 1, (mod(nc-1, nchunk)+1)*ksize/nchunk)
    end do
  endif

contains

  !> Unpack levels ks:ke of a segment.
  subroutine unpack_segment (n, ks, ke)
    integer, intent(in) :: n !< Index of the segment
    integer, intent(in) :: ks, ke

    MPP_TYPE_, pointer, contiguous :: field(:,:,:)
    integer :: nfield, l
    integer :: is, ie, js, je, ni, nj, pos

    is = group%unpack_is(n); ie = group%unpack_ie(n); ni = ie-is+1
    js = group%unpack_js(n); je = group%unpack_je(n); nj = je-js+1
    pos = group%unpack_buffer_pos(n) + buffer_start_pos + (ks-1)*nj*ni
    nfield = merge(group%nscalar, group%nvector, group%unpack_type(n) == FIELD_S)

    do l = 1, nfield
      call MPP_GROUP_FIELD_(group, group%unpack_type(n), l, field)
      if (use_device_ptr) then
        call MPP_GROUP_UNPACK_DEVICE_(buffer, field, lbound(field,1), ubound(field,1), &
                                      lbound(field,2), ubound(field,2), ksize, &
                                      is, ie, js, je, ks, ke, pos)
      else
        call MPP_GROUP_UNPACK_(buffer, field, lbound(field,1), ubound(field,1), &
                               lbound(field,2), ubound(field,2), ksize, &
                               is, ie, js, je, ks, ke, pos)
      endif
      pos = pos + ksize*nj*ni
    end do
  end subroutine unpack_segment
end subroutine GROUP_UPDATE_UNPACK_

subroutine GROUP_UPDATE_UNPACK_GENERAL_ (group, buffer, buffer_start_pos)
  type(mpp_group_update_type), intent(in) :: group
  MPP_TYPE_, intent(in) :: buffer(:)
  integer, intent(in) :: buffer_start_pos
  integer :: n, buffer_pos, pos, ltop, ni, nj, nk, nijk, l

  nk = group%ksize

  do n=group%nunpack,1,-1
     buffer_pos = group%unpack_buffer_pos(n) + buffer_start_pos
     ni = group%unpack_ie(n) - group%unpack_is(n) + 1
     nj = group%unpack_je(n) - group%unpack_js(n) + 1
     if( group%unpack_type(n) == FIELD_S ) then
       ltop = group%nscalar
     else
       ltop = group%nvector
     endif
     nijk = ni*nj*nk

     do l=1,ltop
        pos = buffer_pos + (l-1)*nijk + 1
        call unpack_inner_loop (buffer(pos:), group, group%unpack_type(n), n, l)
     end do
  enddo

contains

  subroutine unpack_inner_loop (buf, group, field_type, ni, l)
    MPP_TYPE_, intent(in) :: buf(:)
    type(mpp_group_update_type), intent(in), target :: group
    integer, intent(in) :: field_type !< FIELD_S, FIELD_X, or FIELD_Y
    integer, intent(in) :: ni
    integer, intent(in) :: l !< Index of the field within group

    integer, allocatable, dimension(:) :: lb, ub, n
    MPP_TYPE_, pointer :: field2d(:,:)
    MPP_TYPE_, pointer :: field3d(:,:,:)
    MPP_TYPE_, pointer :: field4d(:,:,:,:)

    integer :: ix, iy, iz1, iz2 !< Indices of the domain-decomposed dimensions
    integer :: nd !< Number of dimensions
    integer :: i1, i2, i3, i4
    integer :: is0, js0

    integer :: i(4) !< indices of the current point in the field
    integer :: idx !< converted 1d index for the buffer

    select case (field_type)
      case (FIELD_S)
        ix = group%ix_s
        iy = group%iy_s
        is0 = group%is_s
        js0 = group%js_s

        nd = size(group%shape_s)
        allocate (lb(nd), ub(nd), n(nd))

        lb = 1
        ub = group%shape_s

        select case(nd)
          case (2)
            call c_f_pointer(group%addrs_s(l), field2d, group%shape_s)
          case (3)
            call c_f_pointer(group%addrs_s(l), field3d, group%shape_s)
          case (4)
            call c_f_pointer(group%addrs_s(l), field4d, group%shape_s)
        end select
      case (FIELD_X)
        ix = group%ix_v
        iy = group%iy_v
        is0 = group%is_x
        js0 = group%js_x

        nd = size(group%shape_x)
        allocate (lb(nd), ub(nd), n(nd))

        lb = 1
        ub = group%shape_x

        select case(nd)
          case (2)
            call c_f_pointer(group%addrs_x(l), field2d, group%shape_x)
          case (3)
            call c_f_pointer(group%addrs_x(l), field3d, group%shape_x)
          case (4)
            call c_f_pointer(group%addrs_x(l), field4d, group%shape_x)
        end select
      case (FIELD_Y)
        ix = group%ix_v
        iy = group%iy_v
        is0 = group%is_y
        js0 = group%js_y

        nd = size(group%shape_y)
        allocate (lb(nd), ub(nd), n(nd))

        lb = 1
        ub = group%shape_y

        select case(nd)
          case (2)
            call c_f_pointer(group%addrs_y(l), field2d, group%shape_y)
          case (3)
            call c_f_pointer(group%addrs_y(l), field3d, group%shape_y)
          case (4)
            call c_f_pointer(group%addrs_y(l), field4d, group%shape_y)
        end select
    end select

    lb(ix) = group%unpack_is(ni) - is0 + 1
    lb(iy) = group%unpack_js(ni) - js0 + 1

    ub(ix) = group%unpack_ie(ni) - is0 + 1
    ub(iy) = group%unpack_je(ni) - js0 + 1

    n = ub - lb + 1

    select case (nd)
      case (2)
        !$omp parallel do default(shared) private(i, idx)
        do i2=lb(2),ub(2)
          do i1=lb(1),ub(1)
            i(1) = i1
            i(2) = i2
            idx = n(ix)*(i(iy)-lb(iy)) + (i(ix)-lb(ix)) + 1
            field2d(i1,i2) = buf(idx)
          end do
        end do
      case (3)
        iz1 = 1 + 2 + 3 - ix - iy
        !$omp parallel do default(shared) private(i, idx)
        do i3=lb(3),ub(3)
          do i2=lb(2),ub(2)
            do i1=lb(1),ub(1)
              i(1) = i1
              i(2) = i2
              i(3) = i3
              idx = n(ix)*( n(iy)*(i(iz1)-1) + (i(iy)-lb(iy))) + (i(ix)-lb(ix)) + 1
              field3d(i1,i2,i3) = buf(idx)
            end do
          end do
        end do
      case (4)
        iz1 = trailz(sum(2**[1,2,3,4]) - 2**ix - 2**iy)
        iz2 = 1 + 2 + 3 + 4 - ix - iy - iz1
        !$omp parallel do default(shared) private(i, idx)
        do i4=lb(4),ub(4)
          do i3=lb(3),ub(3)
            do i2=lb(2),ub(2)
              do i1=lb(1),ub(1)
                i(1) = i1
                i(2) = i2
                i(3) = i3
                i(4) = i4
                idx = n(ix)*( n(iy)*( n(iz1)*(i(iz2)-1) + (i(iz1)-1)) + (i(iy)-lb(iy))) + (i(ix)-lb(ix)) + 1
                field4d(i1,i2,i3,i4) = buf(idx)
              end do
            end do
          end do
        end do
    end select
  end subroutine unpack_inner_loop
end subroutine GROUP_UPDATE_UNPACK_GENERAL_
