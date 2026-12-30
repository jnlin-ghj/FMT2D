program fmt2d

use type_definitions2d
use global_variables2d
use mod_rays2d
use read_tomo2d
use mod_fmt2d
use mod_phases2d

implicit none

integer :: n, m, i, j, k, ns, ipath, itf, step, iz, ix
integer :: ntf, vtype, prev_tf
integer :: t1, t2, t3, t4, count_rate, count_max
integer :: path_id, nrec_total, iobs, idx
integer :: nobs_geom, nx_smesh, nz_smesh, nx_refl, nx_sed
integer :: ip, ierr_ph, nr
integer, allocatable :: n_valid_phase(:)
integer :: nn, n_valid_top, n_alive_sweep, n_valid_fmm
integer :: n_updated, mm, icell, ixx, izz, i1, i2, i3, ii, jj, m_top, m_below

real(kind=dp) :: vwater, vair, z_seafloor, z_sedbot, z_moho, t_arrival
real(kind=dp) :: dtdx, dtdz, dtdz_sq, dx_if, v_loc, dtdz_orig
real(kind=dp) :: avg_sed_thick, avg_moho_depth
real(kind=dp) :: psedp_max_offset, pmp_min_offset, pmp_max_offset
real(kind=dp) :: src_x, rec_offset
real(kind=dp) :: dist_direct, t_direct_water, t_pg_fmm, t_pg_total
type(Ttime_field2d), pointer :: tf_ptr

real(kind=dp), allocatable :: xpos(:), topo(:), zpos_rel(:), vel(:,:)
real(kind=dp), allocatable :: refl_x(:), refl_z(:)
real(kind=dp), allocatable :: sed_x(:), sed_z(:)
real(kind=dp), allocatable :: obs_x(:), obs_z(:)
real(kind=dp), allocatable :: rec_x(:), rec_z(:)
integer, allocatable :: obs_id(:), rec_phase(:)
real(kind=dp), allocatable :: geom_obs_time(:), geom_uncertainty(:)

real(kind=dp), allocatable :: water_corr(:)
real(kind=dp), allocatable :: entry_x_arr(:,:), entry_z_arr(:,:)

type(Tsource2d), pointer :: s
type(Treceiver2d), pointer :: rec
type(Tray2d), pointer :: ray
type(Tregion2d), pointer :: reg
type(Tintersection2d), pointer :: isec

character(len=256) :: smesh_vp_file, refl_file, sed_file, geom_file
character(len=256) :: arrivals_file, obs_file, rays_prefix
logical :: write_rays

call system_clock(t1, count_rate, count_max)

write(*,'(A)') '============================================'
write(*,'(A)') '  FMT2D - Fast Marching Tomography 2D'
write(*,'(A)') '  Pure P-wave forward modeling'
write(*,'(A)') '============================================'
write(*,*)

! Read input file (8 lines)
open(1, file='fmt2d.in', status='old', action='read')
read(1, '(A)') smesh_vp_file
read(1, '(A)') refl_file
read(1, '(A)') sed_file
read(1, '(A)') geom_file
read(1, *) write_rays
read(1, '(A)') arrivals_file
read(1, '(A)') obs_file
read(1, '(A)') rays_prefix
close(1)

write(*,'(A,A)') '  smesh_vp:   ', trim(smesh_vp_file)
write(*,'(A,A)') '  refl_file:  ', trim(refl_file)
write(*,'(A,A)') '  sed_file:   ', trim(sed_file)
write(*,'(A,A)') '  geom_file:  ', trim(geom_file)
write(*,'(A,L)') '  write_rays: ', write_rays
write(*,'(A,A)') '  arrivals:   ', trim(arrivals_file)
write(*,'(A,A)') '  obs_file:   ', trim(obs_file)
write(*,'(A,A)') '  rays_prefix:', trim(rays_prefix)
write(*,*)

! Read velocity mesh, reflection interface, sediment interface, geometry
call read_smesh(smesh_vp_file, nx_smesh, nz_smesh, vwater, xpos, topo, zpos_rel, vel, vair)
vwater_global = vwater
vair_global = vair
call read_refl(refl_file, nx_refl, refl_x, refl_z)
call read_refl(sed_file, nx_sed, sed_x, sed_z)
call read_geom(geom_file, nobs_geom, obs_x, obs_z, nrec_total, rec_x, rec_z, obs_id, rec_phase, geom_obs_time, geom_uncertainty)

write(*,*)
write(*,'(A)') '  Building FMT2D model...'

! ============================================================
! 5 interfaces: top, seafloor, sed_bot, Moho, bottom
! ============================================================
n_interfaces = 5
allocate(intrface(n_interfaces))

do n = 1, n_interfaces
   call interface2d_defaults(intrface(n))
   intrface(n)%id = n
end do

! Interface 1: top (z=0)
intrface(1)%nx = nx_smesh
intrface(1)%nnode = nx_smesh
intrface(1)%dx = xpos(2) - xpos(1)
intrface(1)%x0 = xpos(1)
allocate(intrface(1)%x(nx_smesh), intrface(1)%z_nodes(nx_smesh))
intrface(1)%x = xpos
intrface(1)%z_nodes = 0.0_dp

! Interface 2: seafloor
intrface(2)%nx = nx_smesh
intrface(2)%nnode = nx_smesh
intrface(2)%dx = xpos(2) - xpos(1)
intrface(2)%x0 = xpos(1)
allocate(intrface(2)%x(nx_smesh), intrface(2)%z_nodes(nx_smesh))
intrface(2)%x = xpos
intrface(2)%z_nodes = topo

! Interface 3: sediment bottom
intrface(3)%nx = nx_sed
intrface(3)%nnode = nx_sed
intrface(3)%dx = sed_x(2) - sed_x(1)
intrface(3)%x0 = sed_x(1)
allocate(intrface(3)%x(nx_sed), intrface(3)%z_nodes(nx_sed))
intrface(3)%x = sed_x
intrface(3)%z_nodes = sed_z

! Interface 4: Moho
intrface(4)%nx = nx_refl
intrface(4)%nnode = nx_refl
intrface(4)%dx = refl_x(2) - refl_x(1)
intrface(4)%x0 = refl_x(1)
allocate(intrface(4)%x(nx_refl), intrface(4)%z_nodes(nx_refl))
intrface(4)%x = refl_x
intrface(4)%z_nodes = refl_z

! Interface 5: bottom
intrface(5)%nx = nx_smesh
intrface(5)%nnode = nx_smesh
intrface(5)%dx = xpos(2) - xpos(1)
intrface(5)%x0 = xpos(1)
allocate(intrface(5)%x(nx_smesh), intrface(5)%z_nodes(nx_smesh))
intrface(5)%x = xpos
intrface(5)%z_nodes = zpos_rel(nz_smesh) + maxval(topo)

write(*,'(A)') '  Interfaces set up'
write(*,'(A,F8.2,A,F8.2)') '    Iface 1 (top):     z = ', minval(intrface(1)%z_nodes), ' to ', maxval(intrface(1)%z_nodes)
write(*,'(A,F8.2,A,F8.2)') '    Iface 2 (seafloor):z = ', minval(intrface(2)%z_nodes), ' to ', maxval(intrface(2)%z_nodes)
write(*,'(A,F8.2,A,F8.2)') '    Iface 3 (sed_bot): z = ', minval(intrface(3)%z_nodes), ' to ', maxval(intrface(3)%z_nodes)
write(*,'(A,F8.2,A,F8.2)') '    Iface 4 (Moho):    z = ', minval(intrface(4)%z_nodes), ' to ', maxval(intrface(4)%z_nodes)
write(*,'(A,F8.2,A,F8.2)') '    Iface 5 (bottom):  z = ', minval(intrface(5)%z_nodes), ' to ', maxval(intrface(5)%z_nodes)

! ============================================================
! Velocity grid (P-wave only)
! ============================================================
n_vgrids = 1
n_vtypes = 1
allocate(vgrid(n_vgrids, NVTYPE))

do n = 1, n_vgrids
   do m = 1, NVTYPE
      call vgrid2d_defaults(vgrid(n, m))
   end do
end do

vgrid(1, VTYPE_P)%nx = nx_smesh
vgrid(1, VTYPE_P)%nz = nz_smesh
vgrid(1, VTYPE_P)%dx = xpos(2) - xpos(1)
vgrid(1, VTYPE_P)%dz = zpos_rel(2) - zpos_rel(1)
vgrid(1, VTYPE_P)%x0 = xpos(1)
vgrid(1, VTYPE_P)%z0 = zpos_rel(1)
vgrid(1, VTYPE_P)%nnode = nx_smesh * nz_smesh

allocate(vgrid(1, VTYPE_P)%x(nx_smesh))
allocate(vgrid(1, VTYPE_P)%z(nz_smesh))
allocate(vgrid(1, VTYPE_P)%velocity(NVTYPE, nx_smesh, nz_smesh))
allocate(vgrid(1, VTYPE_P)%velocity_init(NVTYPE, nx_smesh, nz_smesh))
allocate(vgrid(1, VTYPE_P)%active(NVTYPE, nx_smesh, nz_smesh))

vgrid(1, VTYPE_P)%x = xpos
vgrid(1, VTYPE_P)%z = zpos_rel
vgrid(1, VTYPE_P)%active = .false.

do n = 1, nx_smesh
   do m = 1, nz_smesh
      vgrid(1, VTYPE_P)%velocity(VTYPE_P, n, m) = vel(n, m)
      vgrid(1, VTYPE_P)%velocity_init(VTYPE_P, n, m) = vel(n, m)
   end do
end do

write(*,'(A)') '  Velocity grid set up'

! ============================================================
! Propagation grid (resample velocity to uniform dz)
! ============================================================
allocate(pgrid)
call pgrid2d_defaults(pgrid)

pgrid%nx = nx_smesh
pgrid%dz = xpos(2) - xpos(1)
pgrid%dx = pgrid%dz
pgrid%z0 = 0.0_dp
pgrid%zmax = zpos_rel(nz_smesh) + maxval(topo) + 5.0_dp
pgrid%nz = nint((pgrid%zmax - pgrid%z0) / pgrid%dz) + 1
pgrid%x0 = xpos(1)
pgrid%xmax = xpos(nx_smesh)
pgrid%tolerance = min(pgrid%dx, pgrid%dz) * 0.01_dp
pgrid%is_main_grid = .true.
pgrid%index_x0 = 1

allocate(pgrid%x(pgrid%nx), pgrid%z(pgrid%nz))
do n = 1, pgrid%nx
   pgrid%x(n) = pgrid%x0 + (n-1)*pgrid%dx
end do
do n = 1, pgrid%nz
   pgrid%z(n) = pgrid%z0 + (n-1)*pgrid%dz
end do

write(*,'(A,I6,A,I6)') '  Propagation grid: nx=', pgrid%nx, ' nz=', pgrid%nz
write(*,'(A,F8.2,A,F8.2)') '  x range: ', pgrid%x(1), ' to ', pgrid%x(pgrid%nx)
write(*,'(A,F8.2,A,F8.2)') '  z range: ', pgrid%z(1), ' to ', pgrid%z(pgrid%nz)

! Resample velocity to propagation grid
block
  integer :: nz_new, iz_new, iz_old, ix_new
  real(kind=dp) :: dz_new, z_val, wz_old
  real(kind=dp), allocatable :: zpos_new(:), vel_new(:,:)
  real(kind=dp) :: pz_rel_node, z_sf_node, wx_z_node
  integer :: ivx_z_node

  dz_new = pgrid%dz
  nz_new = pgrid%nz

  write(*,'(A,I6,A,F8.4)') '  Resampling: nz_new=', nz_new, ' dz_new=', dz_new

  allocate(zpos_new(nz_new), vel_new(nx_smesh, nz_new))
  do iz_new = 1, nz_new
    zpos_new(iz_new) = (iz_new - 1) * dz_new
  end do

  do ix_new = 1, nx_smesh
    ivx_z_node = ix_new
    if (ivx_z_node < 1) ivx_z_node = 1
    if (ivx_z_node >= nx_smesh) ivx_z_node = nx_smesh - 1
    wx_z_node = dble(ix_new - ivx_z_node)
    if (wx_z_node < 0.0_dp) wx_z_node = 0.0_dp
    if (wx_z_node > 1.0_dp) wx_z_node = 1.0_dp
    z_sf_node = (1.0_dp - wx_z_node) * topo(ivx_z_node) + wx_z_node * topo(ivx_z_node + 1)

    do iz_new = 1, nz_new
      z_val = zpos_new(iz_new)
      pz_rel_node = z_val - z_sf_node

      if (pz_rel_node < 0.0_dp) then
        vel_new(ix_new, iz_new) = vwater_global
      else if (pz_rel_node >= zpos_rel(nz_smesh)) then
        vel_new(ix_new, iz_new) = vel(ix_new, nz_smesh)
      else
        do iz_old = 1, nz_smesh - 1
          if (pz_rel_node >= zpos_rel(iz_old) .and. pz_rel_node < zpos_rel(iz_old+1)) exit
        end do
        if (iz_old >= nz_smesh) iz_old = nz_smesh - 1
        wz_old = (pz_rel_node - zpos_rel(iz_old)) / (zpos_rel(iz_old+1) - zpos_rel(iz_old))
        vel_new(ix_new, iz_new) = (1.0_dp - wz_old) * vel(ix_new, iz_old) + &
                                   wz_old * vel(ix_new, iz_old+1)
      end if
    end do
  end do

  ! Replace velocity grid with resampled version
  if (associated(vgrid(1, VTYPE_P)%x)) deallocate(vgrid(1, VTYPE_P)%x)
  if (associated(vgrid(1, VTYPE_P)%z)) deallocate(vgrid(1, VTYPE_P)%z)
  if (associated(vgrid(1, VTYPE_P)%velocity)) deallocate(vgrid(1, VTYPE_P)%velocity)
  if (associated(vgrid(1, VTYPE_P)%velocity_init)) deallocate(vgrid(1, VTYPE_P)%velocity_init)
  if (associated(vgrid(1, VTYPE_P)%active)) deallocate(vgrid(1, VTYPE_P)%active)

  nz_smesh = nz_new
  vgrid(1, VTYPE_P)%nz = nz_new
  vgrid(1, VTYPE_P)%dz = dz_new
  vgrid(1, VTYPE_P)%z0 = zpos_new(1)
  vgrid(1, VTYPE_P)%nnode = nx_smesh * nz_new

  allocate(vgrid(1, VTYPE_P)%x(nx_smesh))
  allocate(vgrid(1, VTYPE_P)%z(nz_new))
  allocate(vgrid(1, VTYPE_P)%velocity(NVTYPE, nx_smesh, nz_new))
  allocate(vgrid(1, VTYPE_P)%velocity_init(NVTYPE, nx_smesh, nz_new))
  allocate(vgrid(1, VTYPE_P)%active(NVTYPE, nx_smesh, nz_new))

  vgrid(1, VTYPE_P)%x = xpos
  vgrid(1, VTYPE_P)%z = zpos_new
  vgrid(1, VTYPE_P)%active = .false.

  do ix_new = 1, nx_smesh
    ivx_z_node = ix_new
    if (ivx_z_node < 1) ivx_z_node = 1
    if (ivx_z_node >= nx_smesh) ivx_z_node = nx_smesh - 1
    wx_z_node = dble(ix_new - ivx_z_node)
    if (wx_z_node < 0.0_dp) wx_z_node = 0.0_dp
    if (wx_z_node > 1.0_dp) wx_z_node = 1.0_dp
    z_sf_node = (1.0_dp - wx_z_node) * topo(ivx_z_node) + wx_z_node * topo(ivx_z_node + 1)

    do iz_new = 1, nz_new
      vgrid(1, VTYPE_P)%velocity(VTYPE_P, ix_new, iz_new) = vel_new(ix_new, iz_new)
      vgrid(1, VTYPE_P)%velocity_init(VTYPE_P, ix_new, iz_new) = vel_new(ix_new, iz_new)
      pz_rel_node = zpos_new(iz_new) - z_sf_node
      if (pz_rel_node >= 0.0_dp) then
        vgrid(1, VTYPE_P)%active(VTYPE_P, ix_new, iz_new) = .true.
      end if
    end do
  end do

  deallocate(zpos_rel, vel)
  allocate(zpos_rel(nz_new), vel(nx_smesh, nz_new))
  zpos_rel = zpos_new
  vel = vel_new

  deallocate(zpos_new, vel_new)

  write(*,'(A,I6,A,I6)') '  Velocity grid (resampled): nx=', nx_smesh, ' nz=', nz_smesh
end block

! ============================================================
! Intersections
! ============================================================
n_intersections = n_interfaces
allocate(intersection(n_intersections))
do n = 1, n_intersections
   call intersection2d_defaults(intersection(n))
   intersection(n)%id = n
end do

do n = 1, n_intersections
   call find_intersection2d(intersection(n), intrface(n), pgrid)
   write(*,'(A,I0,A,I8)') '  Intersection ', n, ' nnode=', intersection(n)%nnode
end do

! ============================================================
! Regions: water(1), sediment(2), crust(3), mantle(4), combined_all(5),
!          combined_sed_crust(6)
! Region 5 = sediment+crust+mantle combined (seafloor to bottom)
!            Used for Pg (diving wave) — global first arrival
! Region 6 = sediment+crust combined (seafloor to Moho)
!            Used for PmP (Moho reflection) up-going wave
! ============================================================
n_regions = 6
allocate(region(n_regions))

do n = 1, 4
   call region2d_defaults(region(n))
   region(n)%id = n
   region(n)%ivgrid = 1
   region(n)%itop => intersection(n)
   region(n)%ibot => intersection(n+1)

   if (region(n)%itop%nnode == 0 .or. region(n)%ibot%nnode == 0) then
      write(*,'(A,I0,A)') '  Region ', n, ' does not exist'
      region(n)%nnode = 0
      cycle
   endif

   call define_region2d(region(n), region(n)%itop, region(n)%ibot, pgrid)

   write(*,'(A,I0,A,I8)') '  Region ', n, ' nnode=', region(n)%nnode
end do

! Region 5: sediment+crust+mantle combined (seafloor to bottom)
if (associated(intersection(2)%rright_node_id)) deallocate(intersection(2)%rright_node_id)
if (associated(intersection(5)%rleft_node_id)) deallocate(intersection(5)%rleft_node_id)

call region2d_defaults(region(5))
region(5)%id = 5
region(5)%ivgrid = 1
region(5)%itop => intersection(2)  ! seafloor
region(5)%ibot => intersection(5)  ! bottom

call define_region2d(region(5), region(5)%itop, region(5)%ibot, pgrid)

write(*,'(A,I0,A,I8)') '  Region 5 (combined all) nnode=', region(5)%nnode

intersection(2)%regright => region(5)
intersection(5)%regleft => region(5)

! Region 6: sediment+crust combined (seafloor to Moho)
! Used for PmP Moho reflection up-going wave
call region2d_defaults(region(6))
region(6)%id = 6
region(6)%ivgrid = 1
region(6)%itop => intersection(2)  ! seafloor
region(6)%ibot => intersection(4)  ! Moho

call define_region2d(region(6), region(6)%itop, region(6)%ibot, pgrid)

write(*,'(A,I0,A,I8)') '  Region 6 (seafloor->Moho) nnode=', region(6)%nnode

write(*,'(A)') '  Calling tag_regular_nodes2d...'
call tag_regular_nodes2d(pgrid)
write(*,'(A)') '  Calling velocities_to_grid2d...'
call velocities_to_grid2d(pgrid)
write(*,'(A)') '  Calling velocities_to_intersection2d...'
do n = 1, n_intersections
   call velocities_to_intersection2d(intersection(n))
end do
write(*,'(A)') '  Calling velocities_to_region2d...'
do n = 1, n_regions
   if (region(n)%nnode > 0) then
      write(*,'(A,I0)') '    region ', n
      call velocities_to_region2d(region(n), pgrid)
   endif
end do

write(*,'(A)') '  Velocities assigned'

do n = 2, n_regions
   if (region(n)%nnode > 0) then
      call tag_active_vgrid_nodes2d(region(n))
   endif
end do

! Set remaining intersection region pointers
intersection(1)%regleft => null()
intersection(1)%regright => region(1)
intersection(3)%regleft => region(2)
intersection(3)%regright => region(3)
intersection(4)%regleft => region(3)
intersection(4)%regright => region(4)
intersection(5)%regright => null()

write(*,'(A)') '  Model setup complete'
write(*,*)

call system_clock(t2, count_rate, count_max)

! ============================================================
! Sources and receivers
! ============================================================
n_sources = nobs_geom
n_receivers = nrec_total

allocate(source(n_sources))
do n = 1, n_sources
   call source2d_defaults(source(n))
   source(n)%id = n
   source(n)%x = obs_x(n)
   source(n)%z = obs_z(n)
end do

allocate(receiver(n_receivers))
allocate(water_corr(n_receivers))
allocate(water_time(n_receivers))
allocate(rec_x_orig(n_receivers))
allocate(rec_z_orig(n_receivers))
allocate(in_water(n_receivers))
allocate(entry_x_best(n_receivers))
allocate(entry_z_best(n_receivers))
entry_x_best = 0.0_dp
entry_z_best = 0.0_dp

do n = 1, n_receivers
   call receiver2d_defaults(receiver(n))
   receiver(n)%id = n
   rec_x_orig(n) = rec_x(n)
   rec_z_orig(n) = rec_z(n)
   receiver(n)%x = rec_x(n)
   z_seafloor = interpolate_iface_z(intrface(2), rec_x(n))
   if (rec_z(n) < z_seafloor) then
      in_water(n) = .true.
      receiver(n)%z = z_seafloor
      water_corr(n) = (z_seafloor - rec_z(n)) / vwater
   else
      in_water(n) = .false.
      receiver(n)%z = rec_z(n)
      water_corr(n) = 0.0_dp
   endif
   water_time(n) = water_corr(n)
end do

write(*,'(A,I0)') '  Sources:   ', n_sources
write(*,'(A,I0)') '  Receivers: ', n_receivers

! ============================================================
! Compute offset thresholds for PsedP and PmP based on model geometry
! ============================================================
! Average sediment thickness below seafloor
avg_sed_thick = 0.0_dp
do n = 1, intrface(3)%nx
   z_seafloor = interpolate_iface_z(intrface(2), intrface(3)%x(n))
   avg_sed_thick = avg_sed_thick + (intrface(3)%z_nodes(n) - z_seafloor)
end do
avg_sed_thick = avg_sed_thick / dble(intrface(3)%nx)

! Average Moho depth below seafloor
avg_moho_depth = 0.0_dp
do n = 1, intrface(4)%nx
   z_seafloor = interpolate_iface_z(intrface(2), intrface(4)%x(n))
   avg_moho_depth = avg_moho_depth + (intrface(4)%z_nodes(n) - z_seafloor)
end do
avg_moho_depth = avg_moho_depth / dble(intrface(4)%nx)

! PsedP: max offset approx 6*sediment thickness (ray angle < ~80 deg from vertical)
psedp_max_offset = 6.0_dp * avg_sed_thick
! PmP: min offset = 3 km, max offset = 30 km
pmp_min_offset = 3.0_dp
pmp_max_offset = 30.0_dp

write(*,'(A,F8.2,A)') '  Avg sediment thickness: ', avg_sed_thick, ' km'
write(*,'(A,F8.2,A)') '  Avg Moho depth:         ', avg_moho_depth, ' km'
write(*,'(A,F8.2,A)') '  PsedP max offset:       ', psedp_max_offset, ' km'
write(*,'(A,F8.2,A,F8.2,A)') '  PmP offset range:       ', pmp_min_offset, ' - ', pmp_max_offset, ' km'
write(*,'(A)') '  Pg_ss offset range:     0 - 50 km'

! Read custom phases; fall back to the built-in 5 phases when phases.in is absent
call read_phases_file('phases.in', ierr_ph)
if (ierr_ph /= 0) then
   call build_default_phases(1.0_dp, 1.0_dp, 1.0_dp, psedp_max_offset, &
        pmp_min_offset, pmp_max_offset)
end if
allocate(n_valid_phase(n_phase_def))
n_valid_phase = 0
allocate(entry_x_arr(n_receivers, max(10, n_phase_def)))
allocate(entry_z_arr(n_receivers, max(10, n_phase_def)))
entry_x_arr = 0.0_dp
entry_z_arr = 0.0_dp

! ============================================================
! Define 5 P-wave phases:
!   1 = Pg     (diving wave - global first arrival)
!   2 = PsedP  (sediment bottom reflection)
!   3 = PmP    (Moho reflection)
!   4 = Pg_ss  (Pg sea-surface multiple: solid up -> water up -> reflect -> water down)
!   5 = Pg_ss2 (water-first multiple: water up -> surface reflect -> water down -> solid diving -> water up)
!
! Time fields:
!   tf1:  Point-source FMM in region 5 (combined_all) - Pg
!   tf2:  Point-source FMM in region 2 (sediment) - PsedP down
!   tf3:  Reflect at sed_bot, sweep back through region 2 - PsedP up
!   tf4:  Point-source FMM in region 6 (seafloor->Moho) - PmP down
!   tf5:  Reflect at Moho, sweep P-wave back through region 6 - PmP up
!   tf6:  Transfer tf1 to seafloor, FMM in water up to sea surface  - Pg_ss
!   tf7:  Transfer tf6 to sea surface, reflect, FMM down in water   - Pg_ss
!   tf8:  Transfer tf7 to seafloor, reflect, FMM water up to receiver - Pg_ss
!   tf9:  Point-source FMM in water (region 1), sweep up from seafloor - Pg_ss2
!   tf10: Transfer tf9 to sea surface, reflect, FMM water down to seafloor - Pg_ss2
!   tf11: Transfer tf10 to seafloor, FMM in solid (region 5) - Pg_ss2
!   tf12: Transfer tf11 to seafloor, FMM water up to receiver - Pg_ss2
! ============================================================

do ns = 1, n_sources
   s => source(ns)

   ! Place source on seafloor
   z_seafloor = interpolate_iface_z(intrface(2), s%x)
   s%z = z_seafloor
   s%on_interface = .true.
   s%topint_id = 2
   s%botint_id = 2
   s%region_id = 5

   ! Build path and time_field structures from the phase definitions
   call setup_source_paths(s)

   write(*,'(A,I0,A,F8.2,A,F8.2,A,F8.2)') '  Source ', ns, ' at x=', s%x, ' z=', s%z, &
      ' seafloor=', z_seafloor

end do

! Assign phases from column 4 of geom.dat or from the configured offset windows
do n = 1, n_receivers
   iobs = obs_id(n)
   if (rec_phase(n) >= 1 .and. rec_phase(n) <= n_phase_def) then
      ! Phase given explicitly
      receiver(n)%n_rays = 1
      allocate(receiver(n)%ray(1))
      call ray2d_defaults(receiver(n)%ray(1))
      receiver(n)%ray(1)%source_id = iobs
      receiver(n)%ray(1)%raypath_id = rec_phase(n)
      receiver(n)%ray(1)%source => source(iobs)
   else
      ! Assign automatically from the offset windows in the phase definitions
      src_x = obs_x(iobs)
      rec_offset = abs(rec_x(n) - src_x)

      nr = 0
      do ip = 1, n_phase_def
         if (rec_offset >= phase_offset_min(ip) .and. &
             rec_offset <= phase_offset_max(ip)) nr = nr + 1
      end do
      receiver(n)%n_rays = nr
      if (nr == 0) cycle
      allocate(receiver(n)%ray(nr))

      m = 0
      do ip = 1, n_phase_def
         if (rec_offset >= phase_offset_min(ip) .and. &
             rec_offset <= phase_offset_max(ip)) then
            m = m + 1
            call ray2d_defaults(receiver(n)%ray(m))
            receiver(n)%ray(m)%source_id = iobs
            receiver(n)%ray(m)%raypath_id = ip
            receiver(n)%ray(m)%source => source(iobs)
         end if
      end do
   endif
end do

write(*,'(A)') '  Sources and receivers initialized'
write(*,*)

call system_clock(t3, count_rate, count_max)

! ============================================================
! Forward modeling
! ============================================================
write(*,'(A)') '  Starting forward modeling...'
write(*,*)

global_source_counter = 0
n_valid_phase = 0

do ns = 1, n_sources

   s => source(ns)

   write(*,'(A,I0,A,F8.2,A,F8.2)') '  Source ', ns, ' at x=', s%x, ' z=', s%z

   ! Reset all regions
   do n = 1, n_regions
      reg => region(n)
      reg%loaded_tf => null()
      if (reg%nnode == 0) cycle
      reg%node_status = NODE_FAR
      reg%arrivaltime = huge_time
      reg%time_gradient = 0.0_dp
   end do

   call compute_source_time_fields(s)

   ! ============================================================
   ! Trace rays
   ! ============================================================
   do n = 1, n_receivers
      do m = 1, receiver(n)%n_rays
         if (receiver(n)%ray(m)%source_id /= ns) cycle
         path_id = receiver(n)%ray(m)%raypath_id

         ! Check if all required time fields have been computed.
         ! Note: Cannot rely on s%n_time_fields alone because it may skip values
         ! when a region is pinched out (e.g., sediment layer nnode=0).
         block
            logical :: all_tf_ready
            integer :: itf_check, k_tf
            all_tf_ready = .true.
            do k_tf = 1, s%path(path_id)%n_tf
               itf_check = s%path(path_id)%tf_sequence(k_tf)
               if (itf_check < 1 .or. itf_check > s%n_time_fields) then
                  all_tf_ready = .false.
                  exit
               end if
               if (.not. associated(s%time_field(itf_check)%arrivaltime)) then
                  all_tf_ready = .false.
                  exit
               end if
            end do
            if (s%path(path_id)%valid .and. all_tf_ready) then
               ! Use the time field of the last section in the path
               itf = s%path(path_id)%tf_sequence(s%path(path_id)%n_tf)

            ! Direct water wave enabled for this phase (Pg type) and receiver in the water layer
            if (phase_direct_water(path_id) == 1 .and. in_water(n)) then
               dist_direct = sqrt((rec_x_orig(n) - s%x)**2 + (rec_z_orig(n) - s%z)**2)
               t_direct_water = dist_direct / vwater

               ! Find the best Pg entry point and compute Pg travel time
               call find_optimal_entry(s, ns, n, path_id, itf)
               entry_x_best(n) = receiver(n)%x
               entry_z_best(n) = receiver(n)%z
               entry_x_arr(n, path_id) = receiver(n)%x
               entry_z_arr(n, path_id) = receiver(n)%z

               ! Get Pg travel time at the entry point
               tf_ptr => s%time_field(itf)
               if (associated(tf_ptr%reg%arrivaltime)) then
                  call interpolate_arrivaltime2d(tf_ptr%reg, receiver(n)%x, receiver(n)%z, t_pg_fmm)
               else
                  t_pg_fmm = huge_time
               endif
               t_pg_total = t_pg_fmm + water_time(n)

               if (t_direct_water <= t_pg_total) then
                  ! Direct water path is faster: use it as Pg
                  receiver(n)%ray(m)%valid = .true.
                  receiver(n)%ray(m)%direct_water = .true.
                  receiver(n)%ray(m)%receiver_time = t_direct_water
                  water_time(n) = 0.0_dp  ! already included in direct path
                  n_valid_phase(path_id) = n_valid_phase(path_id) + 1
                  ! Restore receiver position
                  receiver(n)%x = rec_x_orig(n)
                  receiver(n)%z = interpolate_iface_z(intrface(2), rec_x_orig(n))
                  cycle
               endif

               ! Pg through solid is faster: trace ray normally
               call trace_ray_from_receiver2d(receiver(n), s, receiver(n)%ray(m))

               if (in_water(n)) then
                  receiver(n)%x = rec_x_orig(n)
                  receiver(n)%z = interpolate_iface_z(intrface(2), rec_x_orig(n))
               endif

               if (receiver(n)%ray(m)%valid) then
                  receiver(n)%ray(m)%receiver_time = receiver(n)%ray(m)%receiver_time &
                       + water_time(n)
                  n_valid_phase(path_id) = n_valid_phase(path_id) + 1
               endif
            else if (phase_receiver_iface(path_id) == 1) then
               ! Phase ends at the sea surface: restore the receiver to its original
               ! water position; the last time field covers the full path, no water_time added.
               receiver(n)%x = rec_x_orig(n)
               receiver(n)%z = rec_z_orig(n)
               call trace_ray_from_receiver2d(receiver(n), s, receiver(n)%ray(m))

               if (receiver(n)%ray(m)%valid) then
                  n_valid_phase(path_id) = n_valid_phase(path_id) + 1
               endif
            else
               ! Non-Pg, non-Pg_ss or non-water receiver: original logic
               if (in_water(n)) then
                  call find_optimal_entry(s, ns, n, path_id, itf)
                  entry_x_best(n) = receiver(n)%x
                  entry_z_best(n) = receiver(n)%z
                  entry_x_arr(n, path_id) = receiver(n)%x
                  entry_z_arr(n, path_id) = receiver(n)%z
               endif

               call trace_ray_from_receiver2d(receiver(n), s, receiver(n)%ray(m))

               if (in_water(n)) then
                  receiver(n)%x = rec_x_orig(n)
                  receiver(n)%z = interpolate_iface_z(intrface(2), rec_x_orig(n))
               endif

               if (receiver(n)%ray(m)%valid) then
                  receiver(n)%ray(m)%receiver_time = receiver(n)%ray(m)%receiver_time &
                       + water_time(n)
                  receiver(n)%ray(m)%water_time = water_time(n)
                  n_valid_phase(path_id) = n_valid_phase(path_id) + 1
               endif
            endif
         else
            receiver(n)%ray(m)%valid = .false.
         endif
         end block
      end do
   end do

   write(*,'(A)') '  Sources done'

   if (write_rays) call write_rays_for_source(s, ns)

   do n = 1, s%n_time_fields
      if (associated(s%time_field(n)%arrivaltime)) deallocate(s%time_field(n)%arrivaltime)
      if (associated(s%time_field(n)%time_gradient)) deallocate(s%time_field(n)%time_gradient)
   end do

   write(*,'(A,I0,A)') '  Source ', ns, ' done.'
   do ip = 1, n_phase_def
      write(*,'(A,A,A,I0)') '    ', trim(phase_name(ip)), ' rays = ', n_valid_phase(ip)
   end do

end do

call system_clock(t4, count_rate, count_max)

write(*,*)
write(*,'(A)') '  Forward modeling complete'
write(*,'(A,F12.2,A)') '  Init time:       ', dble(t2-t1)/dble(count_rate), ' sec'
write(*,'(A,F12.2,A)') '  Setup time:      ', dble(t3-t2)/dble(count_rate), ' sec'
write(*,'(A,F12.2,A)') '  Propagation time:', dble(t4-t3)/dble(count_rate), ' sec'
do ip = 1, n_phase_def
   write(*,'(A,A,A,I0)') '  Valid ', trim(phase_name(ip)), ' rays: ', n_valid_phase(ip)
end do

call write_arrivals2d()

write(*,*)
write(*,'(A)') '  FMT2D finished'

contains

! ============================================================
! Helper subroutines
! ============================================================

function interpolate_iface_z(iface, px) result(z_val)
  type(Tinterface2d) :: iface
  real(kind=dp) :: px, z_val
  integer :: ixx
  real(kind=dp) :: w

  if (iface%nx < 2) then
     z_val = iface%z_nodes(1)
     return
  endif

  ixx = floor((px - iface%x(1)) / iface%dx) + 1
  if (ixx < 1) then
     z_val = iface%z_nodes(1)
     return
  endif
  if (ixx >= iface%nx) then
     z_val = iface%z_nodes(iface%nx)
     return
  endif

  w = (px - iface%x(ixx)) / iface%dx
  if (w < 0.0_dp) w = 0.0_dp
  if (w > 1.0_dp) w = 1.0_dp

  z_val = (1.0_dp - w)*iface%z_nodes(ixx) + w*iface%z_nodes(ixx+1)
end function interpolate_iface_z


subroutine transfer_times_to_intersection(isec, tf)
  type(Tintersection2d) :: isec
  type(Ttime_field2d) :: tf
  integer :: n, m
  logical :: copied

  if (.not. associated(isec%arrivaltime)) then
     allocate(isec%arrivaltime(isec%nnode))
     allocate(isec%time_gradient(2, isec%nnode))
  endif

  isec%arrivaltime = huge_time
  isec%time_gradient = 0.0_dp

  if (.not. associated(tf%reg)) return

  copied = .false.

  ! Use per-region boundary node IDs (safe from overwrite by later define_region2d calls)
  if (isec%id == tf%reg%ibot%id) then
     copied = .true.
     do n = 1, isec%nnode
        m = 0
        if (associated(tf%reg%ibot_rnode_id)) m = tf%reg%ibot_rnode_id(n)
         if (m > 0 .and. m <= tf%reg%nnode) then
            if (associated(tf%arrivaltime) .and. m <= size(tf%arrivaltime)) then
               isec%arrivaltime(n) = tf%arrivaltime(m)
            else
               isec%arrivaltime(n) = tf%reg%arrivaltime(m)
            endif
            if (associated(tf%time_gradient) .and. m <= size(tf%time_gradient, 2)) then
               isec%time_gradient(1:2, n) = tf%time_gradient(1:2, m)
            else
               isec%time_gradient(1:2, n) = tf%reg%time_gradient(1:2, m)
            endif
         endif
     end do
  else if (isec%id == tf%reg%itop%id) then
     copied = .true.
     do n = 1, isec%nnode
        m = 0
        if (associated(tf%reg%itop_rnode_id)) m = tf%reg%itop_rnode_id(n)
         if (m > 0 .and. m <= tf%reg%nnode) then
            if (associated(tf%arrivaltime) .and. m <= size(tf%arrivaltime)) then
               isec%arrivaltime(n) = tf%arrivaltime(m)
            else
               isec%arrivaltime(n) = tf%reg%arrivaltime(m)
            endif
            if (associated(tf%time_gradient) .and. m <= size(tf%time_gradient, 2)) then
               isec%time_gradient(1:2, n) = tf%time_gradient(1:2, m)
            else
               isec%time_gradient(1:2, n) = tf%reg%time_gradient(1:2, m)
            endif
         endif
     end do
  endif

  if (.not. copied) then
     do n = 1, isec%nnode
        call sample_region_time(tf%reg, isec%x(n), isec%z(n), &
             isec%arrivaltime(n), isec%time_gradient(1:2,n))
     end do
  endif

end subroutine transfer_times_to_intersection


subroutine sample_region_time(reg, px, pz, atime, grad)
  type(Tregion2d) :: reg
  real(kind=dp) :: px, pz, atime, grad(2)
  type(Tpropagation_grid2d), pointer :: grid
  integer :: ix, iz, n1, n2, n3, n4, nn
  real(kind=dp) :: w1, w2

  grid => reg%grid

  ix = floor((px - grid%x0) / grid%dx) + 1
  iz = floor((pz - grid%z0) / grid%dz) + 1

  if (ix < 1) ix = 1
  if (ix >= grid%nx) ix = grid%nx - 1
  if (iz < 1) iz = 1
  if (iz >= grid%nz) iz = grid%nz - 1

  w1 = (px - grid%x(ix)) / grid%dx
  w2 = (pz - grid%z(iz)) / grid%dz
  if (w1 < 0.0_dp) w1 = 0.0_dp
  if (w1 > 1.0_dp) w1 = 1.0_dp
  if (w2 < 0.0_dp) w2 = 0.0_dp
  if (w2 > 1.0_dp) w2 = 1.0_dp

  n1 = reg%region_rnode_id(ix, iz)
  n2 = reg%region_rnode_id(ix+1, iz)
  n3 = reg%region_rnode_id(ix, iz+1)
  n4 = reg%region_rnode_id(ix+1, iz+1)

  if (n1 > 0 .and. n2 > 0 .and. n3 > 0 .and. n4 > 0) then
     atime = (1.0_dp-w1)*(1.0_dp-w2)*reg%arrivaltime(n1) + &
          w1*(1.0_dp-w2)*reg%arrivaltime(n2) + &
          (1.0_dp-w1)*w2*reg%arrivaltime(n3) + &
          w1*w2*reg%arrivaltime(n4)
     grad = (1.0_dp-w1)*(1.0_dp-w2)*reg%time_gradient(1:2,n1) + &
          w1*(1.0_dp-w2)*reg%time_gradient(1:2,n2) + &
          (1.0_dp-w1)*w2*reg%time_gradient(1:2,n3) + &
          w1*w2*reg%time_gradient(1:2,n4)
  else
     nn = nearest_region_node(reg, px, pz)
     if (nn > 0) then
        atime = reg%arrivaltime(nn)
        grad = reg%time_gradient(1:2, nn)
     else
        atime = huge_time
        grad = 0.0_dp
     endif
  endif
end subroutine sample_region_time


function nearest_region_node(reg, px, pz) result(nn)
  type(Tregion2d) :: reg
  real(kind=dp) :: px, pz
  integer :: nn, i
  real(kind=dp) :: dist, distmin

  nn = 0
  distmin = 1.0e100_dp
  do i = 1, reg%nnode
     dist = (px - reg%x(i))**2 + (pz - reg%z(i))**2
     if (dist < distmin) then
        distmin = dist
        nn = i
     endif
  end do
end function nearest_region_node


subroutine reflect_gradient_at_interface(isec, target_reg, target_vtype)
  type(Tintersection2d) :: isec
  type(Tregion2d) :: target_reg
  integer :: target_vtype
  integer :: n, target_side
  real(kind=dp) :: norm(2), h, grad_perp, grad_par(2)
  real(kind=dp) :: v_target, p_total, p_par2, p_norm2

  do n = 1, isec%nnode
     call interface_normal2d(isec%x(n), isec, norm(1), norm(2), h)

     if (isec%arrivaltime(n) >= huge_time*0.5_dp) then
        isec%time_gradient(1:2,n) = 0.0_dp
        cycle
     endif

     grad_perp = dot_product(isec%time_gradient(1:2, n), norm)
     grad_par = isec%time_gradient(1:2, n) - grad_perp * norm

     target_side = interface_target_side(isec, target_reg, grad_perp)
     v_target = interface_target_velocity(isec, target_reg, target_vtype, n, target_side)
     if (v_target <= 0.01_dp) then
        isec%arrivaltime(n) = huge_time
        isec%time_gradient(1:2,n) = 0.0_dp
        cycle
     endif

     p_total = 1.0_dp / v_target
     p_par2 = sum(grad_par**2)
     p_norm2 = p_total*p_total - p_par2

     if (p_norm2 < -1.0e-10_dp) then
        isec%arrivaltime(n) = huge_time
        isec%time_gradient(1:2,n) = 0.0_dp
     else
        if (p_norm2 < 0.0_dp) p_norm2 = 0.0_dp
        isec%time_gradient(1:2,n) = grad_par + &
             target_side * sqrt(p_norm2) * norm
     endif
  end do

end subroutine reflect_gradient_at_interface


function interface_target_side(isec, target_reg, grad_perp) result(side)
  type(Tintersection2d) :: isec
  type(Tregion2d) :: target_reg
  real(kind=dp) :: grad_perp
  integer :: side

  if (associated(target_reg%itop)) then
     if (target_reg%itop%id == isec%id) then
        side = 1
        return
     endif
  endif
  if (associated(target_reg%ibot)) then
     if (target_reg%ibot%id == isec%id) then
        side = -1
        return
     endif
  endif

  if (grad_perp < 0.0_dp) then
     side = -1
  else
     side = 1
  endif
end function interface_target_side


function interface_target_velocity(isec, target_reg, vtype, inode, side) result(vel)
  type(Tintersection2d) :: isec
  type(Tregion2d) :: target_reg
  integer :: vtype, inode, side
  real(kind=dp) :: vel
  integer :: m

  vel = 0.0_dp
  if (side > 0) then
     if (associated(isec%vel_bot)) vel = isec%vel_bot(vtype, inode)
  else
     if (associated(isec%vel_top)) vel = isec%vel_top(vtype, inode)
  endif

  if (vel > 0.01_dp) return

  m = 0
  if (associated(target_reg%itop)) then
     if (target_reg%itop%id == isec%id .and. associated(target_reg%itop_rnode_id)) &
          m = target_reg%itop_rnode_id(inode)
  endif
  if (m == 0 .and. associated(target_reg%ibot)) then
     if (target_reg%ibot%id == isec%id .and. associated(target_reg%ibot_rnode_id)) &
          m = target_reg%ibot_rnode_id(inode)
  endif

  if (m > 0 .and. m <= target_reg%nnode) vel = target_reg%velocity(vtype, m)
end function interface_target_velocity


subroutine write_arrivals2d()
  integer :: iunit, iunit2, ircv, iray, nvalid
  real(kind=dp) :: t_arr, t_solid

  iunit = 40
  open(unit=iunit, file=trim(arrivals_file), status='replace', action='write')

  nvalid = 0
  do ircv = 1, n_receivers
     do iray = 1, receiver(ircv)%n_rays
        if (receiver(ircv)%ray(iray)%valid) nvalid = nvalid + 1
     end do
  end do

  iunit2 = 41
  open(unit=iunit2, file=trim(obs_file), status='replace', action='write')
  write(iunit2, '(I0)') nvalid

  do ircv = 1, n_receivers
     do iray = 1, receiver(ircv)%n_rays
        if (receiver(ircv)%ray(iray)%valid) then
           t_arr = receiver(ircv)%ray(iray)%receiver_time
           t_solid = t_arr - receiver(ircv)%ray(iray)%water_time
        else
           t_arr = -1.0_dp
           t_solid = -1.0_dp
        endif
        write(iunit, '(3I8,2F15.6,F12.6)') ircv, &
             receiver(ircv)%ray(iray)%source_id, &
             receiver(ircv)%ray(iray)%raypath_id, &
             t_arr, t_solid, receiver(ircv)%ray(iray)%water_time
        if (receiver(ircv)%ray(iray)%valid) then
           write(iunit2, '(3I8,F15.6)') ircv, &
                receiver(ircv)%ray(iray)%source_id, &
                receiver(ircv)%ray(iray)%raypath_id, &
                t_arr
        endif
     end do
  end do

  close(iunit)
  close(iunit2)

  ! Write entry points file for inversion (entry_x, entry_z, water_time per ray)
  open(unit=42, file='entry_points.dat', status='replace', action='write')
  write(42, '(I0)') nvalid
  do ircv = 1, n_receivers
     do iray = 1, receiver(ircv)%n_rays
        if (receiver(ircv)%ray(iray)%valid) then
           write(42, '(3I8,2F15.6,F12.6)') ircv, &
                receiver(ircv)%ray(iray)%source_id, &
                receiver(ircv)%ray(iray)%raypath_id, &
                entry_x_arr(ircv, receiver(ircv)%ray(iray)%raypath_id), &
                entry_z_arr(ircv, receiver(ircv)%ray(iray)%raypath_id), &
                receiver(ircv)%ray(iray)%water_time
        endif
     end do
  end do
  close(42)

  write(*,'(A,A,A,I0,A)') '  Observed times written to ', trim(obs_file), ' (', nvalid, ' valid)'
  write(*,'(A,A)') '  Arrivals written to ', trim(arrivals_file)
  write(*,'(A)') '  Entry points written to entry_points.dat'

end subroutine write_arrivals2d


subroutine write_rays_for_source(s, src_id)
  type(Tsource2d), target :: s
  integer :: src_id
  integer :: n, m, k, iunit, isec
  real(kind=dp) :: x_entry, z_sf, x_rcv, z_rcv
  integer :: npts_water
  character(len=64) :: fname

  write(fname, '(A,A,I0,A)') trim(rays_prefix), '_src', src_id, '.dat'
  iunit = 50 + src_id
  open(unit=iunit, file=trim(fname), status='replace', action='write')

  do n = 1, n_receivers
     do m = 1, receiver(n)%n_rays
        if (receiver(n)%ray(m)%source_id /= src_id) cycle
        if (.not. receiver(n)%ray(m)%valid) cycle

        write(iunit, '(A,I0,1X,I0,1X,I0,1X,F12.6)') '> ', src_id, n, &
             receiver(n)%ray(m)%raypath_id, &
             receiver(n)%ray(m)%receiver_time

        ! Direct water path: receiver -> source straight line
        if (receiver(n)%ray(m)%direct_water) then
           x_rcv = rec_x_orig(n)
           z_rcv = rec_z_orig(n)
           ! Recompute dist_direct for this receiver (avoid stale global value)
           dist_direct = sqrt((x_rcv - s%x)**2 + (z_rcv - s%z)**2)
           npts_water = max(3, nint(dist_direct / 0.1_dp) + 1)
           do k = 1, npts_water
              write(iunit, '(F12.6,1X,F12.6)') &
                   x_rcv + (s%x - x_rcv) * dble(k-1) / dble(npts_water-1), &
                   z_rcv + (s%z - z_rcv) * dble(k-1) / dble(npts_water-1)
           end do
           write(iunit, *)
           cycle
        endif

        x_entry = rec_x_orig(n)
        z_sf = interpolate_iface_z(intrface(2), rec_x_orig(n))
        if (in_water(n)) then
           ! Get the entry point from the ray's last section (closest to receiver).
           ! This avoids the bug where entry_x_best(n) is overwritten by later rays
           ! for the same receiver.
           isec = receiver(n)%ray(m)%nsections
           if (associated(receiver(n)%ray(m)%section(isec)%point)) then
              x_entry = receiver(n)%ray(m)%section(isec)%point(1,1)
              z_sf = receiver(n)%ray(m)%section(isec)%point(2,1)
           else
              x_entry = entry_x_best(n)
              z_sf = entry_z_best(n)
           endif
        endif
        x_rcv = rec_x_orig(n)
        z_rcv = rec_z_orig(n)

        if (z_sf > z_rcv + 0.001_dp) then
           write(iunit, '(F12.6,1X,F12.6)') x_rcv, z_rcv
           npts_water = max(2, nint(abs(z_sf - z_rcv) / 0.05_dp) + 1)
           do k = 1, npts_water
              write(iunit, '(F12.6,1X,F12.6)') &
                   x_rcv + (x_entry - x_rcv) * dble(k) / dble(npts_water), &
                   z_rcv + (z_sf - z_rcv) * dble(k) / dble(npts_water)
           end do
        endif

        do isec = receiver(n)%ray(m)%nsections, 1, -1
           if (.not. associated(receiver(n)%ray(m)%section(isec)%point)) cycle
           do k = 1, receiver(n)%ray(m)%section(isec)%npoints
              write(iunit, '(F12.6,1X,F12.6)') &
                   receiver(n)%ray(m)%section(isec)%point(1,k), &
                   receiver(n)%ray(m)%section(isec)%point(2,k)
           end do
        end do
        write(iunit, *)
     end do
  end do

  close(iunit)
end subroutine write_rays_for_source


subroutine find_optimal_entry(s, src_id, ircv, path_id, itf)
  type(Tsource2d), target :: s
  integer :: src_id, ircv, path_id, itf
  integer :: i, nseafloor, nrefine, iref
  real(kind=dp) :: x_test, z_sf, t_fmm, t_water, t_total, t_best
  real(kind=dp) :: dist_water, dist_src, x_best, z_best, wt_best
  real(kind=dp) :: x_left, x_right, dx_refine
  real(kind=dp) :: rx, rz, min_src_dist
  type(Ttime_field2d), pointer :: tf
  type(Tregion2d), pointer :: tf_reg

  rx = rec_x_orig(ircv)
  rz = rec_z_orig(ircv)

  tf => s%time_field(itf)
  if (.not. associated(tf%reg)) return

  tf_reg => tf%reg

  if (associated(tf%arrivaltime)) then
     tf_reg%arrivaltime = tf%arrivaltime
     tf_reg%time_gradient = tf%time_gradient
  endif

  nseafloor = intrface(2)%nx

  ! Minimum distance from source: skip seafloor points too close to the source
  ! where the FMM gradient is zero or near-zero (causes ray tracing failure)
  min_src_dist = 3.0_dp * pgrid%dx

  t_best = huge_time
  x_best = rx
  z_best = interpolate_iface_z(intrface(2), rx)
  wt_best = (z_best - rz) / vwater

  do i = 1, nseafloor
     x_test = intrface(2)%x(i)
     z_sf = intrface(2)%z_nodes(i)

     ! Skip points too close to the source (gradient is zero there)
     dist_src = sqrt((x_test - s%x)**2 + (z_sf - s%z)**2)
     if (dist_src < min_src_dist) cycle

     call interpolate_arrivaltime2d(tf_reg, x_test, z_sf, t_fmm)
     if (t_fmm > huge_time * 0.5) cycle

     dist_water = sqrt((x_test - rx)**2 + (z_sf - rz)**2)
     t_water = dist_water / vwater
     t_total = t_fmm + t_water

     if (t_total < t_best) then
        t_best = t_total
        x_best = x_test
        z_best = z_sf
        wt_best = t_water
     endif
  end do

  if (x_best <= intrface(2)%x(1) .or. x_best >= intrface(2)%x(nseafloor)) then
     receiver(ircv)%x = x_best
     receiver(ircv)%z = z_best
     water_time(ircv) = wt_best
     return
  endif

  do i = 1, nseafloor - 1
     if (x_best >= intrface(2)%x(i) .and. x_best <= intrface(2)%x(i+1)) then
        x_left = intrface(2)%x(i)
        x_right = intrface(2)%x(i+1)
        exit
     endif
  end do

  nrefine = 10
  dx_refine = (x_right - x_left) / dble(nrefine)
  do iref = 1, nrefine - 1
     x_test = x_left + dble(iref) * dx_refine
     z_sf = interpolate_iface_z(intrface(2), x_test)

     ! Skip points too close to the source
     dist_src = sqrt((x_test - s%x)**2 + (z_sf - s%z)**2)
     if (dist_src < min_src_dist) cycle

     call interpolate_arrivaltime2d(tf_reg, x_test, z_sf, t_fmm)
     if (t_fmm > huge_time * 0.5) cycle

     dist_water = sqrt((x_test - rx)**2 + (z_sf - rz)**2)
     t_water = dist_water / vwater
     t_total = t_fmm + t_water

     if (t_total < t_best) then
        t_best = t_total
        x_best = x_test
        z_best = z_sf
        wt_best = t_water
     endif
  end do

  receiver(ircv)%x = x_best
  receiver(ircv)%z = z_best
  water_time(ircv) = wt_best

end subroutine find_optimal_entry


end program fmt2d