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

! Pack the send buffer of a group update on the OpenMP target device: one call of the pack
! kernel for each segment and field. group_update_pack.inc has the loops that run on the host.

! A kernel call packs levels k:ke of a segment. That is all levels when the k-loop is inside the
! kernel. Otherwise it is one level, and the buffer has the layout of the host loop over levels.
nlev = 1
if( .NOT. group%k_loop_inside ) nlev = ksize
do nk = 1, npack*nlev
   n = (nk-1)/nlev + 1
   k = mod((nk-1), nlev) + 1
   ke = k
   if( group%k_loop_inside ) ke = ksize
   pos = group%pack_buffer_pos(n) + buffer_start_pos + (k-1)*group%pack_size(n)
   is = group%pack_is(n); ie = group%pack_ie(n); ni = ie-is+1
   js = group%pack_js(n); je = group%pack_je(n); nj = je-js+1
   rotation = group%pack_rotation(n)
   if( group%pack_type(n) == FIELD_S ) then
      do l=1, group%nscalar  ! loop over number of fields
         ptr_field = group%addrs_s(l)
         call MPP_GROUP_PACK_DEVICE_(buffer, field, group%is_s, group%ie_s, group%js_s, group%je_s, group%ksize_s, &
                          is, ie, js, je, k, ke, pos, rotation, .FALSE.)
         pos = pos + (ke-k+1)*nj*ni
      end do
   else if( group%pack_type(n) == FIELD_X ) then
      ! A rotation by a quarter turn takes the x-component from the y-field. The component
      ! changes sign for two of the rotations, unless the fields are a pair of scalars.
      select case( rotation )
      case( ZERO, ONE_HUNDRED_EIGHTY )
         negate = rotation == ONE_HUNDRED_EIGHTY .AND. .NOT. BTEST(group%flags_v,SCALAR_BIT)
         do l=1, nvector  ! loop over number of fields
            ptr_fieldx = group%addrs_x(l)
            call MPP_GROUP_PACK_DEVICE_(buffer, fieldx, group%is_x, group%ie_x, group%js_x, group%je_x, group%ksize_v, &
                             is, ie, js, je, k, ke, pos, rotation, negate)
            pos = pos + (ke-k+1)*nj*ni
         end do
      case( MINUS_NINETY, NINETY )
         negate = rotation == MINUS_NINETY .AND. .NOT. BTEST(group%flags_v,SCALAR_BIT)
         do l=1, nvector  ! loop over number of fields
            ptr_fieldy = group%addrs_y(l)
            call MPP_GROUP_PACK_DEVICE_(buffer, fieldy, group%is_y, group%ie_y, group%js_y, group%je_y, group%ksize_v, &
                             is, ie, js, je, k, ke, pos, rotation, negate)
            pos = pos + (ke-k+1)*nj*ni
         end do
      end select
   else if( group%pack_type(n) == FIELD_Y ) then
      select case( rotation )
      case( ZERO, ONE_HUNDRED_EIGHTY )
         negate = rotation == ONE_HUNDRED_EIGHTY .AND. .NOT. BTEST(group%flags_v,SCALAR_BIT)
         do l=1, nvector  ! loop over number of fields
            ptr_fieldy = group%addrs_y(l)
            call MPP_GROUP_PACK_DEVICE_(buffer, fieldy, group%is_y, group%ie_y, group%js_y, group%je_y, group%ksize_v, &
                             is, ie, js, je, k, ke, pos, rotation, negate)
            pos = pos + (ke-k+1)*nj*ni
         end do
      case( MINUS_NINETY, NINETY )
         negate = rotation == NINETY .AND. .NOT. BTEST(group%flags_v,SCALAR_BIT)
         do l=1, nvector  ! loop over number of fields
            ptr_fieldx = group%addrs_x(l)
            call MPP_GROUP_PACK_DEVICE_(buffer, fieldx, group%is_x, group%ie_x, group%js_x, group%je_x, group%ksize_v, &
                             is, ie, js, je, k, ke, pos, rotation, negate)
            pos = pos + (ke-k+1)*nj*ni
         end do
      end select
   endif
enddo
