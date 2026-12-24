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

! Unpack the receive buffer of a group update on the OpenMP target device: one call of the unpack
! kernel for each segment and field. group_update_unpack.inc has the loops that run on the host.

! A kernel call unpacks levels k:ke of a segment. That is all levels when the k-loop is inside
! the kernel. Otherwise it is one level, and the buffer has the layout of the host loop over levels.
nlev = 1
if( .NOT. group%k_loop_inside ) nlev = ksize
do nk = nunpack*nlev, 1, -1
   n = (nk-1)/nlev + 1
   k = mod((nk-1), nlev) + 1
   ke = k
   if( group%k_loop_inside ) ke = ksize
   pos = group%unpack_buffer_pos(n) + buffer_start_pos + (k-1)*group%unpack_size(n)
   is = group%unpack_is(n); ie = group%unpack_ie(n); ni = ie-is+1
   js = group%unpack_js(n); je = group%unpack_je(n); nj = je-js+1
   if( group%unpack_type(n) == FIELD_S ) then
      do l=1,nscalar  ! loop over number of fields
         ptr_field = group%addrs_s(l)
         call MPP_GROUP_UNPACK_DEVICE_(buffer, field, group%is_s, group%ie_s, group%js_s, group%je_s, group%ksize_s, &
                            is, ie, js, je, k, ke, pos)
         pos = pos + (ke-k+1)*nj*ni
      end do
   else if( group%unpack_type(n) == FIELD_X ) then
      do l=1,nvector  ! loop over number of fields
         ptr_fieldx = group%addrs_x(l)
         call MPP_GROUP_UNPACK_DEVICE_(buffer, fieldx, group%is_x, group%ie_x, group%js_x, group%je_x, group%ksize_v, &
                            is, ie, js, je, k, ke, pos)
         pos = pos + (ke-k+1)*nj*ni
      end do
   else if( group%unpack_type(n) == FIELD_Y ) then
      do l=1,nvector  ! loop over number of fields
         ptr_fieldy = group%addrs_y(l)
         call MPP_GROUP_UNPACK_DEVICE_(buffer, fieldy, group%is_y, group%ie_y, group%js_y, group%je_y, group%ksize_v, &
                            is, ie, js, je, k, ke, pos)
         pos = pos + (ke-k+1)*nj*ni
      end do
   endif
enddo
