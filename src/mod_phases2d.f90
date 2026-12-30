module mod_phases2d

! Phase (ray path) definitions and generic time-field computation.
!
! A phase is a chain of legs; each leg runs in one region from interface enter_iface to
! interface exit_iface. The first leg is a point-source FMM; later legs start from the
! previous leg's interface time field and do sweep + FMM. Reflection/transmission, Moho
! head-wave correction and water gradient direction follow per-leg flags, not phase ids.
!
! Configuration file phases.in (optional) format:
!   # comment
!   PHASE <id> <name> <n_legs> <weight> <receiver_iface> <direct_water> <offset_min> <offset_max>
!   LEG   <region> <vtype> <enter_iface> <exit_iface> <reflect> <headwave>
!   ... (n_legs LEG lines in total)
!
! interface id: 1=sea surface 2=seafloor 3=base of sedimentary layer 4=Moho 5=model bottom
! vtype: 1=P (only P is supported at present)
! receiver_iface: 1=receiver in water layer (no water time, original position) 2=receiver on seafloor (add water_time)
! direct_water: 1=enable the Pg-style check "take the direct water wave if faster"
! offset_min/max: offset window used when forward modeling assigns phases automatically (inversion only uses column 4 of geom.dat)

  use mod_fmt2d
  implicit none

  integer, parameter :: MAX_PHASES = 64
  integer, parameter :: MAX_LEGS   = 16

  type Tphase_leg2d
    integer :: region      ! region index this leg belongs to
    integer :: vtype       ! velocity type (VTYPE_P)
    integer :: enter_iface ! interface at the source side of this leg
    integer :: exit_iface  ! interface at the receiver side of this leg
    integer :: reflect     ! 1=reflect/transmit the gradient at enter_iface
    integer :: headwave    ! 1=apply Moho head-wave correction after this leg
  end type Tphase_leg2d

  type Tphase_def2d
    integer                          :: id
    character(len=32)                :: name
    integer                          :: n_legs
    real(kind=dp)                    :: weight
    integer                          :: receiver_iface
    integer                          :: direct_water
    real(kind=dp)                    :: offset_min
    real(kind=dp)                    :: offset_max
    type(Tphase_leg2d)               :: leg(MAX_LEGS)
  end type Tphase_def2d

  integer, save :: n_phase_def = 0
  type(Tphase_def2d), save :: phase_def(MAX_PHASES)

contains

  ! ------------------------------------------------------------------
  ! Read phases.in. ierr=1 means the file is absent (caller uses built-in phases).
  ! A malformed existing file stops immediately to avoid silently wrong phases.
  ! ------------------------------------------------------------------
  subroutine read_phases_file(fname, ierr)
    character(len=*), intent(in)  :: fname
    integer, intent(out)          :: ierr

    integer :: iunit, ios, ip, k, ncur
    integer :: need_legs(MAX_PHASES)
    character(len=512) :: line
    character(len=32)  :: tag

    ierr = 1
    open(newunit=iunit, file=trim(fname), status='old', action='read', iostat=ios)
    if (ios /= 0) return

    ierr = 0
    n_phase_def = 0
    ncur = 0
    need_legs = 0

    do
      read(iunit, '(A)', iostat=ios) line
      if (ios /= 0) exit

      ! Strip Windows CR and inline comments
      do k = 1, len_trim(line)
        if (line(k:k) == char(13)) line(k:k) = ' '
      end do
      k = index(line, '#')
      if (k == 1) cycle
      if (k > 1) line = line(1:k-1)
      if (len_trim(line) == 0) cycle

      read(line, *, iostat=ios) tag
      if (ios /= 0) cycle

      select case (trim(tag))
      case ('PHASE', 'phase', 'Phase')
        if (n_phase_def >= MAX_PHASES) then
          write(*,'(A,I0)') 'Error: phases.in has more than MAX_PHASES phases: ', MAX_PHASES
          stop 1
        end if
        n_phase_def = n_phase_def + 1
        ncur = n_phase_def
        read(line, *, iostat=ios) tag, phase_def(ncur)%id, phase_def(ncur)%name, &
             need_legs(ncur), phase_def(ncur)%weight, phase_def(ncur)%receiver_iface, &
             phase_def(ncur)%direct_water, phase_def(ncur)%offset_min, phase_def(ncur)%offset_max
        if (ios /= 0) then
          write(*,'(A,A)') 'Error: cannot parse PHASE line: ', trim(line)
          stop 1
        end if
        phase_def(ncur)%n_legs = 0

      case ('LEG', 'leg', 'Leg')
        if (ncur == 0) then
          write(*,'(A)') 'Error: LEG line appears before any PHASE line'
          stop 1
        end if
        phase_def(ncur)%n_legs = phase_def(ncur)%n_legs + 1
        k = phase_def(ncur)%n_legs
        if (k > MAX_LEGS) then
          write(*,'(A,I0)') 'Error: phases.in leg count exceeds MAX_LEGS: ', MAX_LEGS
          stop 1
        end if
        read(line, *, iostat=ios) tag, phase_def(ncur)%leg(k)%region, &
             phase_def(ncur)%leg(k)%vtype, phase_def(ncur)%leg(k)%enter_iface, &
             phase_def(ncur)%leg(k)%exit_iface, phase_def(ncur)%leg(k)%reflect, &
             phase_def(ncur)%leg(k)%headwave
        if (ios /= 0) then
          write(*,'(A,A)') 'Error: cannot parse LEG line: ', trim(line)
          stop 1
        end if

      case default
        write(*,'(A,A)') '  phases.in: ignoring unrecognized line: ', trim(line)
      end select
    end do
    close(iunit)

    if (n_phase_def < 1) then
      write(*,'(A)') 'Error: phases.in contains no PHASE definition'
      stop 1
    end if

    call validate_phases(need_legs, .true.)

    write(*,'(A,A)') '  Read phases: ', trim(fname)
    do ip = 1, n_phase_def
      write(*,'(A,I3,A,A,A,I2,A,F7.2)') '    phase ', phase_def(ip)%id, ' ', &
           trim(phase_def(ip)%name), ' n_legs=', phase_def(ip)%n_legs, &
           ' weight=', phase_def(ip)%weight
    end do

  end subroutine read_phases_file

  ! ------------------------------------------------------------------
  ! Validate the phase definitions: sequential ids, matching leg counts,
  ! legal region/interface/vtype, and equal shared interface of adjacent legs.
  ! ------------------------------------------------------------------
  subroutine validate_phases(need_legs, strict)
    integer, intent(in)  :: need_legs(MAX_PHASES)
    logical, intent(in)  :: strict

    integer :: ip, k

    do ip = 1, n_phase_def
      if (phase_def(ip)%id /= ip) then
        write(*,'(A,I0,A,I0)') 'Error: phase id must be sequential from 1; got id=', &
             phase_def(ip)%id, ' at position ', ip
        stop 1
      end if
      if (phase_def(ip)%n_legs < 1 .or. phase_def(ip)%n_legs /= need_legs(ip)) then
        write(*,'(A,A,A,I0,A,I0)') 'Error: phase ', trim(phase_def(ip)%name), &
             ' declares ', need_legs(ip), ' legs but has ', phase_def(ip)%n_legs
        stop 1
      end if
      if (phase_def(ip)%receiver_iface /= 1 .and. phase_def(ip)%receiver_iface /= 2) then
        write(*,'(A,A)') 'Error: receiver_iface must be 1 or 2 for phase ', &
             trim(phase_def(ip)%name)
        stop 1
      end if
      do k = 1, phase_def(ip)%n_legs
        if (strict) then
          if (phase_def(ip)%leg(k)%region < 1 .or. &
              phase_def(ip)%leg(k)%region > n_regions) then
            write(*,'(A,A,A,I0)') 'Error: invalid region in phase ', &
                 trim(phase_def(ip)%name), ' leg ', k
            stop 1
          end if
          if (phase_def(ip)%leg(k)%enter_iface < 1 .or. &
              phase_def(ip)%leg(k)%enter_iface > n_intersections .or. &
              phase_def(ip)%leg(k)%exit_iface < 1 .or. &
              phase_def(ip)%leg(k)%exit_iface > n_intersections) then
            write(*,'(A,A,A,I0)') 'Error: invalid interface in phase ', &
                 trim(phase_def(ip)%name), ' leg ', k
            stop 1
          end if
        end if
        if (phase_def(ip)%leg(k)%vtype /= VTYPE_P) then
          write(*,'(A,A)') 'Warning: only VTYPE_P is supported; phase ', &
               trim(phase_def(ip)%name)
        end if
        if (k > 1) then
          if (phase_def(ip)%leg(k)%enter_iface /= phase_def(ip)%leg(k-1)%exit_iface) then
            write(*,'(A,A,A,I2)') 'Error: phase ', trim(phase_def(ip)%name), &
                 ' legs are not continuous at leg ', k
            stop 1
          end if
        end if
      end do
    end do

  end subroutine validate_phases

  ! ------------------------------------------------------------------
  ! Built-in set of 5 phases (default when phases.in is absent; behavior unchanged).
  ! ------------------------------------------------------------------
  subroutine build_default_phases(wt_pmp, wt_pgss, wt_psed, psed_max, pmp_min, pmp_max)
    real(kind=dp), intent(in) :: wt_pmp, wt_pgss, wt_psed
    real(kind=dp), intent(in) :: psed_max, pmp_min, pmp_max

    n_phase_def = 5

    phase_def(1)%id = 1
    phase_def(1)%name = 'Pg'
    phase_def(1)%n_legs = 1
    phase_def(1)%weight = 1.0_dp
    phase_def(1)%receiver_iface = 2
    phase_def(1)%direct_water = 1
    phase_def(1)%offset_min = 0.0_dp
    phase_def(1)%offset_max = 1.0e9_dp
    call set_leg(1, 1, 5, VTYPE_P, 2, 5, 0, 0)

    phase_def(2)%id = 2
    phase_def(2)%name = 'PsedP'
    phase_def(2)%n_legs = 2
    phase_def(2)%weight = wt_psed
    phase_def(2)%receiver_iface = 2
    phase_def(2)%direct_water = 0
    phase_def(2)%offset_min = 3.0_dp
    phase_def(2)%offset_max = psed_max
    call set_leg(2, 1, 2, VTYPE_P, 2, 3, 0, 0)
    call set_leg(2, 2, 2, VTYPE_P, 3, 2, 1, 0)

    phase_def(3)%id = 3
    phase_def(3)%name = 'PmP'
    phase_def(3)%n_legs = 2
    phase_def(3)%weight = wt_pmp
    phase_def(3)%receiver_iface = 2
    phase_def(3)%direct_water = 0
    phase_def(3)%offset_min = pmp_min
    phase_def(3)%offset_max = pmp_max
    call set_leg(3, 1, 6, VTYPE_P, 2, 4, 0, 0)
    call set_leg(3, 2, 6, VTYPE_P, 4, 2, 1, 1)

    phase_def(4)%id = 4
    phase_def(4)%name = 'Pg_ss'
    phase_def(4)%n_legs = 4
    phase_def(4)%weight = wt_pgss
    phase_def(4)%receiver_iface = 1
    phase_def(4)%direct_water = 0
    phase_def(4)%offset_min = 0.0_dp
    phase_def(4)%offset_max = 50.0_dp
    call set_leg(4, 1, 5, VTYPE_P, 2, 2, 0, 0)
    call set_leg(4, 2, 1, VTYPE_P, 2, 1, 1, 0)
    call set_leg(4, 3, 1, VTYPE_P, 1, 2, 1, 0)
    call set_leg(4, 4, 1, VTYPE_P, 2, 1, 1, 0)

    phase_def(5)%id = 5
    phase_def(5)%name = 'Pg_ss2'
    phase_def(5)%n_legs = 4
    phase_def(5)%weight = wt_pgss
    phase_def(5)%receiver_iface = 1
    phase_def(5)%direct_water = 0
    ! Automatic phase assignment never yields Pg_ss2, so an inverted (empty)
    ! offset window keeps that behavior; phases given explicitly in geom.dat are unaffected.
    phase_def(5)%offset_min = 1.0e9_dp
    phase_def(5)%offset_max = -1.0e9_dp
    call set_leg(5, 1, 1, VTYPE_P, 2, 1, 0, 0)
    call set_leg(5, 2, 1, VTYPE_P, 1, 2, 1, 0)
    call set_leg(5, 3, 5, VTYPE_P, 2, 2, 1, 0)
    call set_leg(5, 4, 1, VTYPE_P, 2, 1, 1, 0)

    write(*,'(A,I0,A)') '  Using built-in phase set: ', n_phase_def, ' phases'

  end subroutine build_default_phases

  subroutine set_leg(ip, k, ireg, ivt, ienter, iexit, irefl, ihw)
    integer, intent(in) :: ip, k, ireg, ivt, ienter, iexit, irefl, ihw

    phase_def(ip)%leg(k)%region = ireg
    phase_def(ip)%leg(k)%vtype = ivt
    phase_def(ip)%leg(k)%enter_iface = ienter
    phase_def(ip)%leg(k)%exit_iface = iexit
    phase_def(ip)%leg(k)%reflect = irefl
    phase_def(ip)%leg(k)%headwave = ihw

  end subroutine set_leg

  ! ------------------------------------------------------------------
  ! Allocate path and time_field structures for one source and bind the leg flags.
  ! ------------------------------------------------------------------
  subroutine setup_source_paths(s)
    type(Tsource2d), intent(inout) :: s

    integer :: ip, k, tf_id, ntf_total, ireg, ienter, iexit
    type(Tpath2d), pointer :: p
    type(Ttime_field2d), pointer :: tf

    s%n_paths = n_phase_def
    allocate(s%path(n_phase_def))

    ntf_total = 0
    do ip = 1, n_phase_def
      ntf_total = ntf_total + phase_def(ip)%n_legs
    end do
    s%n_time_fields = ntf_total
    allocate(s%time_field(ntf_total))
    do k = 1, ntf_total
      call time_field2d_defaults(s%time_field(k))
      s%time_field(k)%id = k
    end do

    tf_id = 0
    do ip = 1, n_phase_def
      p => s%path(ip)
      call path2d_defaults(p)
      p%id = ip
      p%n_tf = phase_def(ip)%n_legs
      allocate(p%sequence(2*p%n_tf))
      allocate(p%tf_sequence(p%n_tf))
      allocate(p%vtype_sequence(p%n_tf))
      allocate(p%leg_region(p%n_tf))
      allocate(p%leg_enter(p%n_tf))
      allocate(p%leg_exit(p%n_tf))
      allocate(p%leg_reflect(p%n_tf))
      allocate(p%leg_headwave(p%n_tf))

      p%sequence = 0
      p%valid = .true.
      p%used = .true.

      do k = 1, p%n_tf
        ireg = phase_def(ip)%leg(k)%region
        ienter = phase_def(ip)%leg(k)%enter_iface
        iexit = phase_def(ip)%leg(k)%exit_iface

        p%leg_region(k) = ireg
        p%leg_enter(k) = ienter
        p%leg_exit(k) = iexit
        p%leg_reflect(k) = (phase_def(ip)%leg(k)%reflect /= 0)
        p%leg_headwave(k) = (phase_def(ip)%leg(k)%headwave /= 0)
        p%vtype_sequence(k) = phase_def(ip)%leg(k)%vtype

        tf_id = tf_id + 1
        p%tf_sequence(k) = tf_id

        tf => s%time_field(tf_id)
        tf%reg => region(ireg)
        tf%vtype = phase_def(ip)%leg(k)%vtype
        tf%istart => intersection(ienter)
        tf%inonstart => intersection(iexit)

        if (region(ireg)%nnode > 0) then
          allocate(tf%arrivaltime(region(ireg)%nnode))
          allocate(tf%time_gradient(2, region(ireg)%nnode))
          tf%arrivaltime = huge_time
          tf%time_gradient = 0.0_dp
        else
          p%valid = .false.
        end if
      end do

      ! sequence: (1)=0 marks the source; seq(2k)=receiver-side interface of leg k;
      ! seq(2k+1)=source-side interface of leg k+1.
      p%sequence(1) = 0
      do k = 1, p%n_tf
        p%sequence(2*k) = p%leg_exit(k)
      end do
      do k = 1, p%n_tf - 1
        p%sequence(2*k+1) = p%leg_enter(k+1)
      end do
    end do

  end subroutine setup_source_paths

  ! ------------------------------------------------------------------
  ! Generic time-field computation: loop over the phases this source uses, then over legs.
  ! ------------------------------------------------------------------
  subroutine compute_source_time_fields(s)
    type(Tsource2d), intent(inout) :: s

    logical, allocatable :: need(:), done(:)
    integer :: ip, k, itf, ircv, iray, vtype
    logical :: upward
    type(Tpath2d), pointer :: p
    type(Ttime_field2d), pointer :: tf, tf_prev
    type(Tregion2d), pointer :: reg

    allocate(need(n_phase_def))
    allocate(done(s%n_time_fields))
    need = .false.
    done = .false.

    do ircv = 1, n_receivers
      do iray = 1, receiver(ircv)%n_rays
        ip = receiver(ircv)%ray(iray)%raypath_id
        if (receiver(ircv)%ray(iray)%source_id == s%id) then
          if (ip >= 1 .and. ip <= n_phase_def) need(ip) = .true.
        end if
      end do
    end do

    do ip = 1, s%n_paths
      if (.not. need(ip)) cycle
      p => s%path(ip)
      if (.not. p%valid) cycle

      do k = 1, p%n_tf
        itf = p%tf_sequence(k)
        if (done(itf)) cycle

        tf => s%time_field(itf)
        if (.not. associated(tf%reg)) cycle
        reg => tf%reg
        if (reg%nnode <= 0) cycle
        vtype = tf%vtype

        ! Clear the target region
        reg%node_status = NODE_FAR
        reg%arrivaltime = huge_time
        reg%time_gradient = 0.0_dp

        if (k == 1) then
          call initialize_region_from_source2d(reg, s%x, s%z, 0.0_dp, vtype)
        else
          tf_prev => s%time_field(p%tf_sequence(k-1))
          if (associated(tf_prev%reg)) then
            if (associated(tf_prev%arrivaltime)) then
              tf_prev%reg%arrivaltime = tf_prev%arrivaltime
              tf_prev%reg%time_gradient = tf_prev%time_gradient
            end if
          end if
          call transfer_times_to_intersection(tf%istart, tf_prev)
          if (p%leg_reflect(k)) then
            call reflect_gradient_at_interface(tf%istart, reg, vtype)
          end if
          reg%node_status = NODE_FAR
          reg%arrivaltime = huge_time
          reg%time_gradient = 0.0_dp
          call sweep_region_from_interface2d(reg, tf%istart, vtype, s)
        end if

        call propagate2d(reg, vtype)

        ! Fix gradient direction at the water boundary: up-going negative, down-going positive
        if (reg%id == 1) then
          upward = p%leg_exit(k) < p%leg_enter(k)
          call fix_water_top_gradient(reg, upward)
        end if

        ! Moho head-wave correction (up-going legs of PmP type)
        if (p%leg_headwave(k)) then
          call apply_headwave_at_interface(tf%istart, reg, vtype)
        end if

        if (associated(tf%arrivaltime)) then
          tf%arrivaltime(1:reg%nnode) = reg%arrivaltime(1:reg%nnode)
        end if
        if (associated(tf%time_gradient)) then
          tf%time_gradient(1:2,1:reg%nnode) = reg%time_gradient(1:2,1:reg%nnode)
        end if

        if (p%leg_headwave(k)) then
          call transfer_times_to_intersection(tf%istart, tf)
        end if

        done(itf) = .true.
      end do
    end do

    deallocate(need, done)

  end subroutine compute_source_time_fields

  subroutine fix_water_top_gradient(reg, upward)
    type(Tregion2d), intent(inout) :: reg
    logical, intent(in) :: upward

    integer :: ix, m_top, m_below

    do ix = 1, reg%grid%nx
      m_top = reg%region_rnode_id(ix, 1)
      m_below = reg%region_rnode_id(ix, 2)
      if (m_top > 0 .and. m_below > 0) then
        if (upward) then
          if (reg%time_gradient(2, m_top) > 0.0_dp .or. &
              abs(reg%time_gradient(2, m_top)) < 0.01_dp) then
            reg%time_gradient(1:2, m_top) = reg%time_gradient(1:2, m_below)
          end if
        else
          if (reg%time_gradient(2, m_top) < 0.0_dp .or. &
              abs(reg%time_gradient(2, m_top)) < 0.01_dp) then
            reg%time_gradient(1:2, m_top) = reg%time_gradient(1:2, m_below)
          end if
        end if
      end if
    end do

  end subroutine fix_water_top_gradient

  ! ------------------------------------------------------------------
  ! Add head waves along the interface (former PmP-only fix, now driven by leg flags).
  ! ------------------------------------------------------------------
  subroutine apply_headwave_at_interface(isec, reg, vtype)
    type(Tintersection2d), pointer :: isec
    type(Tregion2d), pointer       :: reg
    integer, intent(in)            :: vtype

    real(kind=dp), allocatable :: t_hw(:), v_hw(:)
    integer :: n, m, mm, nn, i3, icell, ixx, izz, ii, jj
    integer :: n_updated
    real(kind=dp) :: dtdx, dtdz, dtdz_sq, dtdz_orig, v_loc, dx_if

    if (.not. associated(isec)) return
    if (isec%nnode <= 0) return

    allocate(t_hw(isec%nnode), v_hw(isec%nnode))
    do n = 1, isec%nnode
      m = 0
      if (associated(isec%rright_node_id)) m = isec%rright_node_id(n)
      if (m == 0 .and. associated(isec%rleft_node_id)) m = isec%rleft_node_id(n)
      if (m > 0 .and. m <= reg%nnode) then
        t_hw(n) = reg%arrivaltime(m)
      else
        t_hw(n) = huge_time
      end if
      v_hw(n) = 0.0_dp
      if (m > 0 .and. m <= reg%nnode) then
        if (reg%node(m)%i1 == 0) then
          i3 = reg%node(m)%i3
          do nn = 1, 4
            icell = isec%ccell_from_inode(nn, i3)
            if (icell > 0) then
              ixx = isec%ccells(icell)%ix
              izz = isec%ccells(icell)%iz
              do ii = 0, 1
                do jj = 0, 1
                  ixx = isec%ccells(icell)%ix + ii
                  izz = isec%ccells(icell)%iz + jj
                  if (ixx >= 1 .and. ixx <= pgrid%nx .and. izz >= 1 .and. izz <= pgrid%nz) then
                    if (pgrid%node_region(ixx, izz) == reg%id) then
                      mm = pgrid%rnode_id(ixx, izz)
                      if (mm > 0 .and. mm <= reg%nnode) then
                        if (reg%node(mm)%i1 > 0) then
                          if (reg%z(mm) > isec%z(n) + 0.5_dp * pgrid%dz) then
                            v_hw(n) = max(v_hw(n), reg%velocity(vtype, mm))
                          end if
                        end if
                      end if
                    end if
                  end if
                end do
              end do
            end if
          end do
        else
          v_hw(n) = reg%velocity(vtype, m)
        end if
      end if
    end do

    dx_if = isec%x(2) - isec%x(1)
    do n = 2, isec%nnode
      v_loc = v_hw(n)
      if (v_loc > 0.0_dp) then
        t_hw(n) = min(t_hw(n), t_hw(n-1) + dx_if / v_loc)
      end if
    end do
    do n = isec%nnode-1, 1, -1
      v_loc = v_hw(n)
      if (v_loc > 0.0_dp) then
        t_hw(n) = min(t_hw(n), t_hw(n+1) + dx_if / v_loc)
      end if
    end do

    n_updated = 0
    do n = 1, isec%nnode
      m = 0
      if (associated(isec%rright_node_id)) m = isec%rright_node_id(n)
      if (m == 0 .and. associated(isec%rleft_node_id)) m = isec%rleft_node_id(n)
      if (m > 0 .and. m <= reg%nnode) then
        if (t_hw(n) < reg%arrivaltime(m) - 1.0e-10_dp) then
          reg%arrivaltime(m) = t_hw(n)
          n_updated = n_updated + 1
        end if
      end if
    end do

    do n = 1, isec%nnode
      m = 0
      if (associated(isec%rright_node_id)) m = isec%rright_node_id(n)
      if (m == 0 .and. associated(isec%rleft_node_id)) m = isec%rleft_node_id(n)
      if (m > 0 .and. m <= reg%nnode) then
        if (reg%node_status(m) == 0) then
          if (reg%node(m)%i1 > 0) then
            call fit_gradient_at_node2d(reg, m, reg%time_gradient(1,m), reg%time_gradient(2,m))
          else
            if (n > 1 .and. n < isec%nnode) then
              dtdx = (t_hw(n+1) - t_hw(n-1)) / (2.0_dp * dx_if)
            else if (n == 1 .and. isec%nnode > 1) then
              dtdx = (t_hw(2) - t_hw(1)) / dx_if
            else if (n == isec%nnode .and. isec%nnode > 1) then
              dtdx = (t_hw(isec%nnode) - t_hw(isec%nnode-1)) / dx_if
            else
              dtdx = 0.0_dp
            end if
            v_loc = v_hw(n)
            if (v_loc > 0.0_dp) then
              dtdz_sq = 1.0_dp / (v_loc * v_loc) - dtdx * dtdx
              if (dtdz_sq > 0.0_dp) then
                dtdz = sqrt(dtdz_sq)
              else
                dtdz = 0.0_dp
              end if
            else
              dtdz = 0.0_dp
            end if
            reg%time_gradient(1, m) = dtdx
            reg%time_gradient(2, m) = dtdz
          end if
        end if
      end if
    end do

    deallocate(t_hw, v_hw)

  end subroutine apply_headwave_at_interface

  ! ------------------------------------------------------------------
  ! Accessors
  ! ------------------------------------------------------------------
  real(kind=dp) function phase_weight(ip)
    integer, intent(in) :: ip
    if (ip >= 1 .and. ip <= n_phase_def) then
      phase_weight = phase_def(ip)%weight
    else
      phase_weight = 1.0_dp
    end if
  end function phase_weight

  integer function phase_receiver_iface(ip)
    integer, intent(in) :: ip
    if (ip >= 1 .and. ip <= n_phase_def) then
      phase_receiver_iface = phase_def(ip)%receiver_iface
    else
      phase_receiver_iface = 2
    end if
  end function phase_receiver_iface

  integer function phase_direct_water(ip)
    integer, intent(in) :: ip
    if (ip >= 1 .and. ip <= n_phase_def) then
      phase_direct_water = phase_def(ip)%direct_water
    else
      phase_direct_water = 0
    end if
  end function phase_direct_water

  real(kind=dp) function phase_offset_min(ip)
    integer, intent(in) :: ip
    if (ip >= 1 .and. ip <= n_phase_def) then
      phase_offset_min = phase_def(ip)%offset_min
    else
      phase_offset_min = 0.0_dp
    end if
  end function phase_offset_min

  real(kind=dp) function phase_offset_max(ip)
    integer, intent(in) :: ip
    if (ip >= 1 .and. ip <= n_phase_def) then
      phase_offset_max = phase_def(ip)%offset_max
    else
      phase_offset_max = -1.0_dp
    end if
  end function phase_offset_max

  function phase_name(ip) result(nm)
    integer, intent(in) :: ip
    character(len=32) :: nm
    if (ip >= 1 .and. ip <= n_phase_def) then
      nm = phase_def(ip)%name
    else
      nm = '?'
    end if
  end function phase_name

end module mod_phases2d
