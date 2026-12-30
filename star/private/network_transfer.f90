! Plan a change of representation without advancing stellar time. Build the
! destination separately so that failure cannot discard the live composition.
module network_transfer
   use const_def, only: dp, qp
   use chem_def, only: chem_isos, num_chem_isos, ih1, ihe4, iprot, ineut
   use chem_lib, only: lookup_ZN
   use net_def, only: Net_General_Info, retained_suffix
   use net_lib, only: alloc_net_handle, free_net_handle, net_ptr, net_start_def, read_net_file, net_finish_def
   use composition_projection, only: minimum_change
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: prepare_network, map_abundances
contains
   subroutine prepare_network(request, old_ids, name, handle, g, ierr)
      character(*), intent(in) :: request
      integer, intent(in) :: old_ids(:)
      character(*), intent(out) :: name
      integer, intent(out) :: handle, ierr
      type(Net_General_Info), pointer :: g
      logical :: add(num_chem_isos)
      integer :: i, j, cid, other, gap, nearest, a, z, mass, stop_mass
      character(len=:), allocatable :: suffix

      handle = 0
      ierr = -1
      if (len_trim(request) == 0 .or. len_trim(request) > len(name)) return
      name = request
      call open_network()
      if (ierr/=0) return
      ! Fixed approximate networks have their own reaction algebra. Their
      ! isotope list must not be extended as if it were a general network.
      if (g% doing_approx21 .or. g% num_isos <= size(old_ids)) return
      add = .false.
      do i=1,size(old_ids)
         cid = old_ids(i)
         if (g% net_iso(cid) > 0 .or. cid == iprot) cycle
         add(cid) = .true.
         ! Connect a retained isotope to the nearest member of its element
         ! via adjacent neutron captures, when the network has neutrons.
         if (g% net_iso(ineut)==0 .or. chem_isos% isomeric_state(cid)/=0) cycle
         z = chem_isos% Z(cid)
         mass = chem_isos% Z_plus_N(cid)
         nearest = huge(nearest)
         stop_mass = mass
         do j=1,g% num_isos
            other = g% chem_id(j)
            if (chem_isos% Z(other)/=z .or. chem_isos% isomeric_state(other)/=0) cycle
            a = chem_isos% Z_plus_N(other)
            gap = abs(mass-a)
            if (gap<nearest .or. (gap==nearest .and. a<stop_mass)) then
               nearest = gap
               stop_mass = a
            end if
         end do
         do a=min(mass,stop_mass)+1,max(mass,stop_mass)-1
            other = lookup_ZN(z,a-z)
            if (other>0) then
               if (g% net_iso(other)==0) add(other) = .true.
            end if
         end do
      end do
      if (.not. any(add)) return
      call free_net_handle(handle)
      handle = 0
      nullify(g)
      suffix = retained_suffix
      if (index(name,retained_suffix)>0) suffix = ','
      do cid=1,num_chem_isos
         if (.not. add(cid)) cycle
         if (len_trim(name)+len(suffix)+len_trim(chem_isos% name(cid))>len(name)) then
            ierr = -1
            write(*,*) 'cannot store retained nuclides in network name for ',trim(request)
            return
         end if
         name = trim(name)//suffix//trim(chem_isos% name(cid))
         suffix = ','
      end do
      call open_network()
      if (ierr/=0) return
      if (any(add .and. g% net_iso(:num_chem_isos) == 0)) then
         call free_net_handle(handle)
         handle = 0
         nullify(g)
         ierr = -1
      end if
   contains
      subroutine open_network()
         handle = alloc_net_handle(ierr)
         if (ierr/=0) return
         call net_start_def(handle,ierr)
         if (ierr==0) call read_net_file(name,handle,ierr)
         if (ierr==0) call net_finish_def(handle,ierr)
         if (ierr==0) call net_ptr(handle,g,ierr)
         if (ierr==0) then
            if (g% net_iso(ih1)==0 .or. g% net_iso(ihe4)==0) ierr = -1
         end if
         if (ierr/=0) then
            call free_net_handle(handle)
            handle = 0
            nullify(g)
         end if
      end subroutine open_network
   end subroutine prepare_network

   subroutine map_abundances(old_ids, g, allow_new, old_x, new_x, bad_zone)
      integer, intent(in) :: old_ids(:)
      type(Net_General_Info), pointer :: g
      logical, intent(in) :: allow_new
      real(dp), intent(in) :: old_x(:,:)
      real(dp), intent(out) :: new_x(:,:)
      integer, intent(out) :: bad_zone
      integer :: i, j, k, cid, n, m
      integer :: dest(size(old_ids))
      real(dp) :: source(2,size(old_ids)), target(2,g% num_isos)
      logical :: fresh(g% num_isos), eligible(g% num_isos), ok
      integer, allocatable :: prefer(:), fallback(:)

      n = g% num_isos
      m = size(old_ids)
      fresh = .true.
      do i=1,m
         cid = old_ids(i)
         source(:,i) = moments(cid)
         j = g% net_iso(cid)
         if (j==0 .and. cid==iprot) j = g% net_iso(ih1)
         dest(i) = j
         if (j>0) fresh(j) = .false.
      end do
      do j=1,n
         cid = g% chem_id(j)
         target(:,j) = moments(cid)
         eligible(j) = cid /= iprot .and. (allow_new .or. .not. fresh(j))
      end do
      ! Prefer exact preservation of every shared component. When reducing
      ! to a subset, contributions may be added to an existing isotope but
      ! never removed. A separate prot slot is solely for bookkeeping.
      prefer = pack([(i,i=1,n)], fresh .and. eligible)
      fallback = pack([(i,i=1,n)], eligible)
      new_x = 0
      bad_zone = 0
      do k=1,size(old_x,2)
         call map_zone(old_x(:m,k),new_x(:n,k),ok)
         if (.not. ok) then
            bad_zone = k
            return
         end if
      end do
   contains
      function moments(id) result(v)
         integer, intent(in) :: id
         real(dp) :: v(2)
         v = [real(chem_isos% Z(id),dp),chem_isos% binding_energy(id)]/chem_isos% Z_plus_N(id)
      end function moments

      subroutine map_zone(x,y,valid)
         real(dp), intent(in) :: x(:)
         real(dp), intent(out) :: y(:)
         logical, intent(out) :: valid
         real(qp) :: missing(3), initial(3), final(3)
         real(dp) :: need(2), w(n)
         integer :: l, d, status, count
         valid = .false.
         if (.not. all(ieee_is_finite(x))) return
         if (minval(x)<0) return
         initial = [sum(real(x,qp)),matmul(real(source,qp),real(x,qp))]
         ! Keep a normalized source's own rounding error instead of changing
         ! every nuclide to remove it. Reject a malformed input composition.
         if (abs(initial(1)-1)>sqrt(epsilon(1d0))) return
         y = 0
         missing = 0
         do l=1,m
            d = dest(l)
            if (d>0) then
               y(d) = y(d)+x(l)
            else
               missing = missing + real(x(l),qp)*[1.0_qp,real(source(:,l),qp)]
            end if
         end do
         if (missing(1)>0) then
            need = real(missing(2:)/missing(1),dp)
            count = size(prefer)
            call minimum_change(target(:,prefer),need,w(:count),status)
            if (status==0) then
               y(prefer) = y(prefer)+real(missing(1),dp)*w(:count)
            else
               count = size(fallback)
               call minimum_change(target(:,fallback),need,w(:count),status)
               if (status/=0) return
               y(fallback) = y(fallback)+real(missing(1),dp)*w(:count)
            end if
         end if
         if (.not. all(ieee_is_finite(y)) .or. minval(y)<0) return
         final = [sum(real(y,qp)),matmul(real(target,qp),real(y,qp))]
         valid = all(abs(final-initial) <= 8*epsilon(1d0)*max(1.0_qp,abs(initial)))
      end subroutine map_zone
   end subroutine map_abundances
end module network_transfer
