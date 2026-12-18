!> Wall-normal tripping along a line around the cross-section of a body.
!!
!! Generalisation of the trip line of Schlatter & Örlü (JFM 710, 2012,
!! doi:10.1017/jfm.2012.324), which A. Peplinski ported from SIMSON/Nek5000
!! to Neko for a flat plate. There the line had to be parallel to a
!! coordinate axis on a plane wall. Here it runs around the body at a fixed
!! streamwise position, e.g. along the girth of a ship hull:
!!
!!   - the force acts along the local wall normal (into the fluid),
!!   - its support is exp(-r)(1-r)^2 for r < 1, with
!!     r = (dx/length_x)^2 + (d/length_n)^2, dx the streamwise distance to
!!     the trip station and d the wall distance,
!!   - along the line it is a sum of Fourier modes with random phases in the
!!     normalised arc length s of the line (number of modes =
!!     line length / length_s), with a steady part and a time-dependent part
!!     that is redrawn every time_interval and blended smoothly in time.
!!
!! The wall distance, wall normal and arc length are found from the wall
!! nodes of the given zones in a band around the trip station. The arc length
!! is parametrised by the polar angle around a centre point in the
!! cross-section plane, so every ray from the centre must hit the wall only
!! once (the section must be star-shaped with respect to the centre). The cut
!! of the parametrisation is the ray from the centre in the positive direction
!! of the second cross-section axis (+z for a streamwise x axis), i.e. through
!! the open waterline of a double-body hull.
!!
!! Usage from a user file: call init() in user%initialize and apply() in
!! user%source_term for the fluid. All lengths and times are in case units.
!! At initialisation the forced points can be written to a CSV file (default,
!! small) or the full fields to an fld file, to check the line before a run.
module trip_hull
  use num_types, only : rp, dp
  use json_module, only : json_file
  use json_utils, only : json_get, json_get_or_default
  use coefs, only : coef_t
  use dofmap, only : dofmap_t
  use field, only : field_t
  use field_list, only : field_list_t
  use fld_file, only : fld_file_t
  use comm, only : NEKO_COMM, MPI_REAL_PRECISION, pe_size, pe_rank
  use mpi_f08, only : MPI_Allgather, MPI_Allgatherv, MPI_Allreduce, &
       MPI_Gather, MPI_Gatherv, MPI_INTEGER, MPI_SUM, MPI_MAX
  use math, only : pi, sort
  use logger, only : neko_log, LOG_SIZE
  use utils, only : neko_error, neko_warning
  use neko_config, only : NEKO_BCKND_DEVICE
  use device, only : device_map, device_unmap, device_memcpy, &
       HOST_TO_DEVICE, glb_cmd_queue
  use device_math, only : device_rzero, device_add2s2, device_col3
  use device_inhom_dirichlet, only : device_inhom_dirichlet_apply_vector
  use, intrinsic :: iso_c_binding, only : c_ptr, C_NULL_PTR, c_associated
  implicit none
  private

  !> Number of stored forcing sets: 1 steady, 2-4 time dependent
  !! (2 newest, 4 oldest), as in the original trip line.
  integer, parameter :: TRIP_NSET = 4
  !> Table points per shortest Fourier wavelength along the line.
  integer, parameter :: TRIP_TAB_PER_MODE = 16

  !> A real vector with its device copy.
  type :: trip_vec_t
     real(kind=rp), allocatable :: x(:)
     type(c_ptr) :: x_d = C_NULL_PTR
  end type trip_vec_t

  type, public :: trip_hull_t
     !> Streamwise axis (1, 2, 3) and the two cross-section axes.
     integer :: ax = 1, bx = 2, cx = 3
     !> Streamwise position of the trip line.
     real(kind=rp) :: x_trip = 0.0_rp
     !> Support half-length streamwise and wall-normal extent.
     real(kind=rp) :: lx = 0.0_rp, ln = 0.0_rp
     !> Length scale along the line (sets the number of modes).
     real(kind=rp) :: ls = 0.0_rp
     !> Refresh interval of the time-dependent part.
     real(kind=rp) :: tdt = 0.0_rp
     !> Amplitudes of the steady and of the time-dependent part.
     real(kind=rp) :: tiamp = 0.0_rp, tdamp = 0.0_rp
     !> Centre of the girth parametrisation in the cross-section plane.
     real(kind=rp) :: cb = 0.0_rp, cc = 0.0_rp
     !> Length of the line and number of Fourier modes.
     real(kind=rp) :: girth = 0.0_rp
     integer :: nmode = 0
     !> Girth table: polar angle of the bin centres, mean wall radius and
     !! normalised arc length there.
     integer :: nbin = 0
     real(kind=rp), allocatable :: th_tab(:), r_tab(:), s_tab(:)
     !> Largest spread of the wall radius within a bin (shape change across
     !! the band), used to widen the quick reject.
     real(kind=rp) :: spread = 0.0_rp
     !> Forced points: mask(0) = m, mask(1:m) linear indices.
     integer :: m = 0
     integer, allocatable :: mask(:)
     type(c_ptr) :: mask_d = C_NULL_PTR
     !> Support weight times inward wall normal, per forced point.
     type(trip_vec_t) :: wx, wy, wz
     !> Normalised arc length (0..1) and wall distance of each forced point.
     real(kind=rp), allocatable :: s(:), d(:)
     !> Forcing sets at the forced points (before weighting).
     type(trip_vec_t) :: frc(TRIP_NSET)
     !> Work arrays: combined forcing and its three components.
     type(trip_vec_t) :: f, fx, fy, fz
     !> Random phases of each set.
     real(kind=rp), allocatable :: rphs(:,:)
     !> Index of the current time interval.
     integer :: ntdt = 0
     !> State of the random number generator.
     integer :: seed = -32, iy = 0, iff = 0
     integer :: ir(97) = 0
     logical :: initialized = .false.
   contains
     procedure, pass(this) :: init => trip_hull_init
     procedure, pass(this) :: apply => trip_hull_apply
     procedure, pass(this) :: free => trip_hull_free
  end type trip_hull_t

contains

  !> Initialise the trip line from a JSON object and the fluid coefficients.
  !! @param params JSON object with the trip parameters (see README.md).
  !! @param coef Coefficients of the fluid (dofmap, mesh, normals).
  !! @param t Current simulation time.
  subroutine trip_hull_init(this, params, coef, t)
    class(trip_hull_t), intent(inout) :: this
    type(json_file), intent(inout) :: params
    type(coef_t), intent(in), target :: coef
    real(kind=rp), intent(in) :: t
    integer, allocatable :: zones(:)
    character(len=:), allocatable :: axis, check_output, check_file
    real(kind=rp), allocatable :: centre(:)
    real(kind=rp), allocatable :: wall(:,:)
    logical :: write_check, centre_given
    integer :: nwall
    character(len=LOG_SIZE) :: log_buf

    call this%free()
    call coef%require_facets('trip_hull')

    call json_get(params, 'zone_indices', zones)
    call json_get(params, 'x_trip', this%x_trip)
    call json_get(params, 'length_x', this%lx)
    call json_get(params, 'length_n', this%ln)
    call json_get(params, 'length_s', this%ls)
    call json_get(params, 'time_interval', this%tdt)
    call json_get(params, 'amplitude_unsteady', this%tdamp)
    call json_get_or_default(params, 'amplitude_steady', this%tiamp, 0.0_rp)
    call json_get_or_default(params, 'streamwise_axis', axis, 'x')
    call json_get_or_default(params, 'girth_bins', this%nbin, 2048)
    call json_get_or_default(params, 'seed', this%seed, -32)
    call json_get_or_default(params, 'check_output', check_output, 'csv')
    ! Older case files: "write_check_field": false switches the output off
    call json_get_or_default(params, 'write_check_field', write_check, &
         .true.)
    if (.not. write_check) check_output = 'none'
    select case (trim(check_output))
    case ('csv')
       call json_get_or_default(params, 'check_file_name', check_file, &
            'trip_hull_check.csv')
    case ('fld')
       call json_get_or_default(params, 'check_file_name', check_file, &
            'trip_hull_check.fld')
    case ('none')
    case default
       call neko_error('trip_hull: check_output must be csv, fld or none')
    end select
    centre_given = params%valid_path('centre')
    if (centre_given) then
       call json_get(params, 'centre', centre)
       if (size(centre) .ne. 2) then
          call neko_error('trip_hull: centre needs two coordinates')
       end if
    end if

    select case (trim(axis))
    case ('x')
       this%ax = 1; this%bx = 2; this%cx = 3
    case ('y')
       this%ax = 2; this%bx = 3; this%cx = 1
    case ('z')
       this%ax = 3; this%bx = 1; this%cx = 2
    case default
       call neko_error('trip_hull: streamwise_axis must be x, y or z')
    end select

    if (this%lx .le. 0.0_rp .or. this%ln .le. 0.0_rp .or. &
         this%ls .le. 0.0_rp .or. this%tdt .le. 0.0_rp) then
       call neko_error('trip_hull: lengths and time_interval must be > 0')
    end if
    if (this%nbin .lt. 16) then
       call neko_error('trip_hull: girth_bins must be at least 16')
    end if

    call neko_log%section('Trip line around body (trip_hull)')

    call trip_hull_gather_wall(this, coef, zones, wall, nwall)
    if (nwall .eq. 0) then
       call neko_error('trip_hull: no wall nodes of the given zones near ' // &
            'x_trip')
    end if

    if (centre_given) then
       this%cb = centre(1)
       this%cc = centre(2)
    else
       ! Centre of the bounding box of the wall nodes in the section
       this%cb = 0.5_rp * (minval(wall(2,:)) + maxval(wall(2,:)))
       this%cc = 0.5_rp * (minval(wall(3,:)) + maxval(wall(3,:)))
    end if

    call trip_hull_girth_table(this, wall, nwall)
    this%nmode = max(1, nint(this%girth / this%ls))

    call trip_hull_find_points(this, coef, wall, nwall)

    write(log_buf, '(A,I0,A,3ES12.4)') 'Wall nodes in band: ', nwall, &
         ', centre (b, c): ', this%cb, this%cc
    call neko_log%message(log_buf)
    write(log_buf, '(A,ES12.4,A,I0)') 'Line length: ', this%girth, &
         ', Fourier modes: ', this%nmode
    call neko_log%message(log_buf)

    ! Random phases and forcing sets at the current time
    allocate(this%rphs(this%nmode, TRIP_NSET))
    this%rphs = 0.0_rp
    this%iff = 0
    this%ntdt = 1 - TRIP_NSET
    if (this%tiamp .gt. 0.0_rp) call trip_hull_draw(this, 1)
    call trip_hull_update(this, t, .true.)

    select case (trim(check_output))
    case ('csv')
       call trip_hull_write_csv(this, coef, check_file)
    case ('fld')
       call trip_hull_write_fld(this, coef, check_file)
    end select

    call neko_log%end_section()
    this%initialized = .true.
  end subroutine trip_hull_init

  !> Gather the wall nodes of the zones within the band around x_trip on all
  !! ranks. Each column of wall holds (x_a, x_b, x_c, n_a, n_b, n_c) with the
  !! inward (into the fluid) unit normal.
  subroutine trip_hull_gather_wall(this, coef, zones, wall, nwall)
    type(trip_hull_t), intent(inout) :: this
    type(coef_t), intent(in) :: coef
    integer, intent(in) :: zones(:)
    real(kind=rp), allocatable, intent(inout) :: wall(:,:)
    integer, intent(out) :: nwall
    real(kind=rp), allocatable :: loc(:,:)
    integer, allocatable :: cnt(:), displ(:)
    integer :: pass, iz, j, f, e, i1, i2, n_loc, ierr, lx, nproc, p
    integer :: idx(3)
    real(kind=rp) :: band, xyz(3), nrm(3)

    lx = coef%Xh%lx
    band = this%lx + 2.0_rp * this%ln
    allocate(loc(6, 1))
    n_loc = 0
    ! First pass counts, second pass stores
    do pass = 1, 2
       if (pass .eq. 2) then
          deallocate(loc)
          allocate(loc(6, max(n_loc, 1)))
          n_loc = 0
       end if
       do iz = 1, size(zones)
          if (zones(iz) .lt. 1 .or. &
               zones(iz) .gt. size(coef%msh%labeled_zones)) then
             call neko_error('trip_hull: invalid zone index')
          end if
          associate (zone => coef%msh%labeled_zones(zones(iz)))
            do j = 1, zone%size
               f = zone%facet_el(j)%x(1)
               e = zone%facet_el(j)%x(2)
               do i2 = 1, lx
                  do i1 = 1, lx
                     idx = facet_point(f, i1, i2, lx)
                     xyz(1) = coef%dof%x%x(idx(1), idx(2), idx(3), e)
                     xyz(2) = coef%dof%y%x(idx(1), idx(2), idx(3), e)
                     xyz(3) = coef%dof%z%x(idx(1), idx(2), idx(3), e)
                     if (abs(xyz(this%ax) - this%x_trip) .gt. band) cycle
                     n_loc = n_loc + 1
                     if (pass .eq. 2) then
                        nrm = -coef%get_normal(idx(1), idx(2), idx(3), e, f)
                        loc(1, n_loc) = xyz(this%ax)
                        loc(2, n_loc) = xyz(this%bx)
                        loc(3, n_loc) = xyz(this%cx)
                        loc(4, n_loc) = nrm(this%ax)
                        loc(5, n_loc) = nrm(this%bx)
                        loc(6, n_loc) = nrm(this%cx)
                     end if
                  end do
               end do
            end do
          end associate
       end do
    end do

    nproc = pe_size
    allocate(cnt(nproc), displ(nproc))
    call MPI_Allgather(6 * n_loc, 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, &
         NEKO_COMM, ierr)
    displ(1) = 0
    do p = 2, nproc
       displ(p) = displ(p-1) + cnt(p-1)
    end do
    nwall = sum(cnt) / 6
    allocate(wall(6, max(nwall, 1)))
    call MPI_Allgatherv(loc, 6 * n_loc, MPI_REAL_PRECISION, wall, cnt, &
         displ, MPI_REAL_PRECISION, NEKO_COMM, ierr)
    deallocate(loc, cnt, displ)
  end subroutine trip_hull_gather_wall

  !> GLL indices (i, j, k) of point (i1, i2) on facet f of an element.
  pure function facet_point(f, i1, i2, lx) result(idx)
    integer, intent(in) :: f, i1, i2, lx
    integer :: idx(3)
    select case (f)
    case (1)
       idx = [1, i1, i2]
    case (2)
       idx = [lx, i1, i2]
    case (3)
       idx = [i1, 1, i2]
    case (4)
       idx = [i1, lx, i2]
    case (5)
       idx = [i1, i2, 1]
    case default
       idx = [i1, i2, lx]
    end select
  end function facet_point

  !> Polar angle around the centre, cut on the +c ray: range (pi/2, 5pi/2].
  pure function polar_angle(this, b, c) result(th)
    type(trip_hull_t), intent(in) :: this
    real(kind=rp), intent(in) :: b, c
    real(kind=rp) :: th
    th = atan2(c - this%cc, b - this%cb)
    th = modulo(th - 0.5_rp * pi, 2.0_rp * pi) + 0.5_rp * pi
  end function polar_angle

  !> Build the table of arc length versus polar angle from the wall nodes.
  !! The wall nodes cover the whole band around the trip station, over which
  !! the section can change (e.g. at a bow). In each angle bin the radius is
  !! therefore fitted linearly in the streamwise distance and taken at the
  !! trip station; a plain mean would mix the sections across the band and
  !! make the radius jump from bin to bin, which lengthens the line. Two
  !! passes of a 1-2-1 filter remove the remaining noise.
  subroutine trip_hull_girth_table(this, wall, nwall)
    type(trip_hull_t), intent(inout) :: this
    real(kind=rp), intent(in) :: wall(:,:)
    integer, intent(in) :: nwall
    real(kind=rp), allocatable :: s0(:), s1(:), s2(:), sr(:), srx(:)
    real(kind=rp), allocatable :: rmin(:), rmax(:), rb(:), slope(:), rtmp(:)
    integer, allocatable :: nb(:)
    real(kind=rp) :: th, th0, th1, dth, r, dx, spread, band, det, resid
    real(kind=rp) :: p0(2), p1(2)
    integer :: i, b, b0, b1, pass
    character(len=LOG_SIZE) :: log_buf

    th0 = huge(1.0_rp)
    th1 = -huge(1.0_rp)
    do i = 1, nwall
       th = polar_angle(this, wall(2,i), wall(3,i))
       th0 = min(th0, th)
       th1 = max(th1, th)
    end do
    dth = (th1 - th0) / real(this%nbin, rp)
    if (dth .le. 0.0_rp) call neko_error('trip_hull: degenerate section')

    allocate(s0(this%nbin), s1(this%nbin), s2(this%nbin), sr(this%nbin), &
         srx(this%nbin), rmin(this%nbin), rmax(this%nbin), rb(this%nbin), &
         slope(this%nbin), rtmp(this%nbin), nb(this%nbin))
    s0 = 0.0_rp
    s1 = 0.0_rp
    s2 = 0.0_rp
    sr = 0.0_rp
    srx = 0.0_rp
    rmin = huge(1.0_rp)
    rmax = 0.0_rp
    nb = 0
    do i = 1, nwall
       th = polar_angle(this, wall(2,i), wall(3,i))
       b = min(this%nbin, max(1, int((th - th0) / dth) + 1))
       r = sqrt((wall(2,i) - this%cb)**2 + (wall(3,i) - this%cc)**2)
       dx = wall(1,i) - this%x_trip
       s0(b) = s0(b) + 1.0_rp
       s1(b) = s1(b) + dx
       s2(b) = s2(b) + dx * dx
       sr(b) = sr(b) + r
       srx(b) = srx(b) + r * dx
       rmin(b) = min(rmin(b), r)
       rmax(b) = max(rmax(b), r)
       nb(b) = nb(b) + 1
    end do

    ! Radius at the trip station per bin: least squares r = rb + slope*dx,
    ! or the mean if all nodes of the bin have the same streamwise position
    spread = 0.0_rp
    do b = 1, this%nbin
       if (nb(b) .eq. 0) cycle
       spread = max(spread, rmax(b) - rmin(b))
       det = s0(b) * s2(b) - s1(b) * s1(b)
       if (det .gt. 1.0e-10_rp * s0(b) * s2(b) .and. nb(b) .ge. 2) then
          rb(b) = (sr(b) * s2(b) - s1(b) * srx(b)) / det
          slope(b) = (s0(b) * srx(b) - s1(b) * sr(b)) / det
       else
          rb(b) = sr(b) / s0(b)
          slope(b) = 0.0_rp
       end if
    end do

    ! Largest deviation from the fit: a ray that hits the wall twice shows up
    ! here, the change of the section across the band does not
    resid = 0.0_rp
    do i = 1, nwall
       th = polar_angle(this, wall(2,i), wall(3,i))
       b = min(this%nbin, max(1, int((th - th0) / dth) + 1))
       r = sqrt((wall(2,i) - this%cb)**2 + (wall(3,i) - this%cc)**2)
       dx = wall(1,i) - this%x_trip
       resid = max(resid, abs(r - rb(b) - slope(b) * dx))
    end do

    ! Empty bins interpolated from their neighbours
    do b = 1, this%nbin
       if (nb(b) .gt. 0) cycle
       b0 = b - 1
       do while (b0 .ge. 1)
          if (nb(b0) .gt. 0) exit
          b0 = b0 - 1
       end do
       b1 = b + 1
       do while (b1 .le. this%nbin)
          if (nb(b1) .gt. 0) exit
          b1 = b1 + 1
       end do
       if (b0 .lt. 1) then
          rb(b) = rb(b1)
       else if (b1 .gt. this%nbin) then
          rb(b) = rb(b0)
       else
          rb(b) = rb(b0) + (rb(b1) - rb(b0)) * real(b - b0, rp) / &
               real(b1 - b0, rp)
       end if
    end do

    ! Two passes of a 1-2-1 filter (end values kept)
    do pass = 1, 2
       rtmp = rb
       do b = 2, this%nbin - 1
          rb(b) = 0.25_rp * rtmp(b-1) + 0.5_rp * rtmp(b) + 0.25_rp * rtmp(b+1)
       end do
    end do

    ! Arc length at the bin centres
    allocate(this%th_tab(this%nbin), this%r_tab(this%nbin), &
         this%s_tab(this%nbin))
    do b = 1, this%nbin
       this%th_tab(b) = th0 + (real(b, rp) - 0.5_rp) * dth
    end do
    this%r_tab = rb
    this%spread = spread
    this%s_tab(1) = 0.5_rp * dth * rb(1)
    do b = 2, this%nbin
       p0 = rb(b-1) * [cos(this%th_tab(b-1)), sin(this%th_tab(b-1))]
       p1 = rb(b) * [cos(this%th_tab(b)), sin(this%th_tab(b))]
       this%s_tab(b) = this%s_tab(b-1) + norm2(p1 - p0)
    end do
    this%girth = this%s_tab(this%nbin) + 0.5_rp * dth * rb(this%nbin)
    this%s_tab = this%s_tab / this%girth

    band = this%lx + 2.0_rp * this%ln
    write(log_buf, '(A,ES12.4,A,ES12.4)') 'Polar angle range: ', th0, &
         ' to ', th1
    call neko_log%message(log_buf)
    write(log_buf, '(A,ES12.4)') 'Max. radius spread within a bin: ', spread
    call neko_log%message(log_buf)
    write(log_buf, '(A,ES12.4)') 'Max. deviation from the section fit: ', &
         resid
    call neko_log%message(log_buf)
    if (resid .gt. 0.25_rp * band .or. spread .gt. 3.0_rp * band) then
       call neko_warning('trip_hull: wall radius not single-valued within ' // &
            'a girth bin; a ray from the centre may hit the wall twice. ' // &
            'Check the centre and the check output.')
    end if

    deallocate(s0, s1, s2, sr, srx, rmin, rmax, rb, slope, rtmp, nb)
  end subroutine trip_hull_girth_table

  !> Normalised arc length (0..1) at polar angle th.
  pure function girth_coordinate(this, th) result(s)
    type(trip_hull_t), intent(in) :: this
    real(kind=rp), intent(in) :: th
    real(kind=rp) :: s, dth, w
    integer :: b
    dth = this%th_tab(2) - this%th_tab(1)
    if (th .le. this%th_tab(1)) then
       s = this%s_tab(1)
    else if (th .ge. this%th_tab(this%nbin)) then
       s = this%s_tab(this%nbin)
    else
       b = min(this%nbin - 1, int((th - this%th_tab(1)) / dth) + 1)
       w = (th - this%th_tab(b)) / dth
       s = (1.0_rp - w) * this%s_tab(b) + w * this%s_tab(b+1)
    end if
    s = min(1.0_rp, max(0.0_rp, s))
  end function girth_coordinate

  !> Find the forced points: wall distance, normal, arc length and weight.
  subroutine trip_hull_find_points(this, coef, wall, nwall)
    type(trip_hull_t), intent(inout) :: this
    type(coef_t), intent(in) :: coef
    real(kind=rp), intent(in) :: wall(:,:)
    integer, intent(in) :: nwall
    real(kind=rp), allocatable :: th_w(:), tmp(:,:)
    integer, allocatable :: perm(:), lidx(:)
    real(kind=rp) :: p(3), q(3), w(3), nw(3), th_p, r_p, r_h, rsearch, dthw
    real(kind=rp) :: d, dmin, dist2, rr, wgt, gap, rmean, shift
    integer :: n, i, k, k0, k1, kbest, m, ierr, m_glb, m_max, iw
    character(len=LOG_SIZE) :: log_buf

    n = coef%dof%size()

    ! Wall nodes sorted by polar angle
    allocate(th_w(nwall), perm(nwall))
    do k = 1, nwall
       th_w(k) = polar_angle(this, wall(2,k), wall(3,k))
    end do
    call sort(th_w, perm, nwall)
    gap = 0.0_rp
    do k = 2, nwall
       gap = max(gap, th_w(k) - th_w(k-1))
    end do
    rmean = this%girth / max(this%th_tab(this%nbin) - this%th_tab(1), &
         epsilon(1.0_rp))
    ! Search radius around a point: support plus the largest node gap
    rsearch = 3.0_rp * this%ln + 2.0_rp * gap * rmean

    allocate(tmp(6, n), lidx(n))
    m = 0
    do i = 1, n
       p(1) = coef%dof%x%x(i,1,1,1)
       p(2) = coef%dof%y%x(i,1,1,1)
       p(3) = coef%dof%z%x(i,1,1,1)
       p = [p(this%ax), p(this%bx), p(this%cx)]
       if (abs(p(1) - this%x_trip) .ge. this%lx) cycle

       ! Quick reject: distance along the ray from the centre, widened by
       ! the change of the section across the band
       th_p = polar_angle(this, p(2), p(3))
       r_p = sqrt((p(2) - this%cb)**2 + (p(3) - this%cc)**2)
       r_h = wall_radius(this, th_p)
       if (abs(r_p - r_h) .gt. rsearch + this%spread) cycle

       ! Nearest wall node within the angular window; the window is also
       ! searched across the cut of the angle (closed sections)
       dthw = 2.0_rp * rsearch / max(r_h, 1.0e-3_rp * rmean)
       dmin = huge(1.0_rp)
       kbest = 0
       do iw = -1, 1
          shift = real(iw, rp) * 2.0_rp * pi
          k0 = lower_bound(th_w, nwall, th_p + shift - dthw)
          k1 = lower_bound(th_w, nwall, th_p + shift + dthw)
          do k = k0, min(k1, nwall)
             dist2 = sum((p - wall(1:3, perm(k)))**2)
             if (dist2 .lt. dmin) then
                dmin = dist2
                kbest = perm(k)
             end if
          end do
       end do
       if (kbest .eq. 0) cycle
       if (sqrt(dmin) .gt. rsearch) cycle

       w = wall(1:3, kbest)
       nw = wall(4:6, kbest)
       d = max(0.0_rp, dot_product(p - w, nw))
       rr = ((p(1) - this%x_trip) / this%lx)**2 + (d / this%ln)**2
       if (rr .ge. 1.0_rp) cycle
       wgt = exp(-rr) * (1.0_rp - rr)**2

       q = p - d * nw
       m = m + 1
       lidx(m) = i
       tmp(1, m) = wgt
       tmp(2:4, m) = nw
       tmp(5, m) = girth_coordinate(this, polar_angle(this, q(2), q(3)))
       tmp(6, m) = d
    end do

    this%m = m
    allocate(this%mask(0:m), this%s(m), this%d(m))
    allocate(this%wx%x(m), this%wy%x(m), this%wz%x(m))
    this%mask(0) = m
    do k = 1, m
       this%mask(k) = lidx(k)
       ! Back to x, y, z components
       q(this%ax) = tmp(2, k)
       q(this%bx) = tmp(3, k)
       q(this%cx) = tmp(4, k)
       this%wx%x(k) = tmp(1, k) * q(1)
       this%wy%x(k) = tmp(1, k) * q(2)
       this%wz%x(k) = tmp(1, k) * q(3)
       this%s(k) = tmp(5, k)
       this%d(k) = tmp(6, k)
    end do

    call MPI_Allreduce(m, m_glb, 1, MPI_INTEGER, MPI_SUM, NEKO_COMM, ierr)
    call MPI_Allreduce(m, m_max, 1, MPI_INTEGER, MPI_MAX, NEKO_COMM, ierr)
    write(log_buf, '(A,I0,A,I0)') 'Forced GLL points: ', m_glb, &
         ', max. per rank: ', m_max
    call neko_log%message(log_buf)
    if (m_glb .eq. 0) then
       call neko_warning('trip_hull: no forced points; length_n or ' // &
            'length_x may be smaller than the near-wall GLL spacing')
    end if

    deallocate(th_w, perm, tmp, lidx)
  end subroutine trip_hull_find_points

  !> Mean radius of the wall at polar angle th, from the girth table.
  pure function wall_radius(this, th) result(r)
    type(trip_hull_t), intent(in) :: this
    real(kind=rp), intent(in) :: th
    real(kind=rp) :: r, dth, w
    integer :: b
    dth = this%th_tab(2) - this%th_tab(1)
    if (th .le. this%th_tab(1)) then
       r = this%r_tab(1)
    else if (th .ge. this%th_tab(this%nbin)) then
       r = this%r_tab(this%nbin)
    else
       b = min(this%nbin - 1, int((th - this%th_tab(1)) / dth) + 1)
       w = (th - this%th_tab(b)) / dth
       r = (1.0_rp - w) * this%r_tab(b) + w * this%r_tab(b+1)
    end if
  end function wall_radius

  !> First index k with a(k) >= v in the ascending array a (n+1 if none).
  pure function lower_bound(a, n, v) result(k)
    integer, intent(in) :: n
    real(kind=rp), intent(in) :: a(n), v
    integer :: k, lo, hi, mid
    lo = 1
    hi = n + 1
    do while (lo .lt. hi)
       mid = (lo + hi) / 2
       if (a(mid) .lt. v) then
          lo = mid + 1
       else
          hi = mid
       end if
    end do
    k = lo
  end function lower_bound

  !> Random number in (0, 1), Numerical Recipes ran2 as in the original.
  function trip_hull_ran2(this) result(ran)
    type(trip_hull_t), intent(inout) :: this
    real(kind=rp) :: ran
    integer, parameter :: m = 714025, ia = 1366, ic = 150889
    real(kind=rp), parameter :: rm = 1.0_rp / real(m, rp)
    integer :: j
    if (this%seed .lt. 0 .or. this%iff .eq. 0) then
       this%iff = 1
       this%seed = mod(ic - this%seed, m)
       do j = 1, 97
          this%seed = mod(ia * this%seed + ic, m)
          this%ir(j) = this%seed
       end do
       this%seed = mod(ia * this%seed + ic, m)
       this%iy = this%seed
    end if
    j = 1 + (97 * this%iy) / m
    this%iy = this%ir(j)
    ran = real(this%iy, rp) * rm
    this%seed = mod(ia * this%seed + ic, m)
    this%ir(j) = this%seed
  end function trip_hull_ran2

  !> Draw a new set of random phases into set j.
  subroutine trip_hull_draw(this, j)
    type(trip_hull_t), intent(inout) :: this
    integer, intent(in) :: j
    integer :: l
    do l = 1, this%nmode
       this%rphs(l, j) = 2.0_rp * pi * trip_hull_ran2(this)
    end do
  end subroutine trip_hull_draw

  !> Evaluate the forcing of phase set j at the forced points:
  !! sum_l sin(2 pi l s + phi_l), via a table on a uniform grid in s.
  subroutine trip_hull_eval_set(this, j)
    type(trip_hull_t), intent(inout) :: this
    integer, intent(in) :: j
    real(kind=dp), allocatable :: tab(:)
    complex(kind=dp) :: z, rot
    integer :: ntab, l, k
    real(kind=rp) :: u, w

    if (this%m .eq. 0) return
    ntab = TRIP_TAB_PER_MODE * this%nmode + 1
    allocate(tab(ntab))
    tab = 0.0_dp
    do l = 1, this%nmode
       z = cmplx(cos(real(this%rphs(l, j), dp)), &
            sin(real(this%rphs(l, j), dp)), kind=dp)
       rot = cmplx(cos(2.0_dp * real(pi, dp) * l / real(ntab - 1, dp)), &
            sin(2.0_dp * real(pi, dp) * l / real(ntab - 1, dp)), kind=dp)
       do k = 1, ntab
          tab(k) = tab(k) + aimag(z)
          z = z * rot
       end do
    end do
    do k = 1, this%m
       u = this%s(k) * real(ntab - 1, rp)
       l = min(ntab - 1, int(u) + 1)
       w = u - real(l - 1, rp)
       this%frc(j)%x(k) = real((1.0_rp - w) * tab(l) + w * tab(l+1), rp)
    end do
    deallocate(tab)
  end subroutine trip_hull_eval_set

  !> Advance the random phases to time t and refresh the forcing sets.
  subroutine trip_hull_update(this, t, reset)
    type(trip_hull_t), intent(inout) :: this
    real(kind=rp), intent(in) :: t
    logical, intent(in) :: reset
    integer :: itmp, kl, j, nnew, jfirst

    itmp = int(t / this%tdt)
    nnew = itmp - this%ntdt
    do kl = this%ntdt + 1, itmp
       do j = TRIP_NSET, 3, -1
          this%rphs(:, j) = this%rphs(:, j-1)
       end do
       call trip_hull_draw(this, 2)
    end do
    this%ntdt = itmp
    if (this%m .eq. 0) return

    if (reset) then
       do j = 1, TRIP_NSET
          if (.not. allocated(this%frc(j)%x)) then
             allocate(this%frc(j)%x(this%m))
             this%frc(j)%x = 0.0_rp
          end if
       end do
       if (.not. allocated(this%f%x)) then
          allocate(this%f%x(this%m), this%fx%x(this%m), this%fy%x(this%m), &
               this%fz%x(this%m))
       end if
       jfirst = 1
       if (this%tiamp .le. 0.0_rp) jfirst = 2
       do j = jfirst, TRIP_NSET
          call trip_hull_eval_set(this, j)
       end do
       if (NEKO_BCKND_DEVICE .eq. 1) call trip_hull_to_device(this)
       return
    end if

    if (nnew .le. 0) return
    ! Shift the stored sets and evaluate only the new ones
    nnew = min(nnew, TRIP_NSET - 1)
    do j = TRIP_NSET, 2 + nnew, -1
       this%frc(j)%x = this%frc(j - nnew)%x
    end do
    do j = 2, 1 + nnew
       call trip_hull_eval_set(this, j)
    end do
    if (NEKO_BCKND_DEVICE .eq. 1) then
       do j = 2, TRIP_NSET
          call device_memcpy(this%frc(j)%x, this%frc(j)%x_d, this%m, &
               HOST_TO_DEVICE, sync = .false.)
       end do
    end if
  end subroutine trip_hull_update

  !> Map all per-point arrays to the device and copy them.
  subroutine trip_hull_to_device(this)
    type(trip_hull_t), intent(inout) :: this
    integer :: j
    if (.not. c_associated(this%mask_d)) then
       call device_map(this%mask, this%mask_d, this%m + 1)
       call device_map(this%wx%x, this%wx%x_d, this%m)
       call device_map(this%wy%x, this%wy%x_d, this%m)
       call device_map(this%wz%x, this%wz%x_d, this%m)
       call device_map(this%f%x, this%f%x_d, this%m)
       call device_map(this%fx%x, this%fx%x_d, this%m)
       call device_map(this%fy%x, this%fy%x_d, this%m)
       call device_map(this%fz%x, this%fz%x_d, this%m)
       do j = 1, TRIP_NSET
          call device_map(this%frc(j)%x, this%frc(j)%x_d, this%m)
       end do
    end if
    call device_memcpy(this%mask, this%mask_d, this%m + 1, HOST_TO_DEVICE, &
         sync = .false.)
    call device_memcpy(this%wx%x, this%wx%x_d, this%m, HOST_TO_DEVICE, &
         sync = .false.)
    call device_memcpy(this%wy%x, this%wy%x_d, this%m, HOST_TO_DEVICE, &
         sync = .false.)
    call device_memcpy(this%wz%x, this%wz%x_d, this%m, HOST_TO_DEVICE, &
         sync = .false.)
    do j = 1, TRIP_NSET
       call device_memcpy(this%frc(j)%x, this%frc(j)%x_d, this%m, &
            HOST_TO_DEVICE, sync = .false.)
    end do
    call device_memcpy(this%fz%x, this%fz%x_d, this%m, HOST_TO_DEVICE, &
         sync = .true.)
  end subroutine trip_hull_to_device

  !> Add the trip force at time t to the right-hand side fields.
  !! @param rhs The fluid right-hand side fields (u, v, w components). Neko
  !! hands the user source term zeroed work fields and adds them to the
  !! total right-hand side afterwards.
  !! @param t Current simulation time.
  subroutine trip_hull_apply(this, rhs, t)
    class(trip_hull_t), intent(inout) :: this
    type(field_list_t), intent(inout) :: rhs
    real(kind=rp), intent(in) :: t
    real(kind=rp) :: theta0, b, c_new, c_old
    integer :: j_new, j_old, k, idx

    if (.not. this%initialized) then
       call neko_error('trip_hull: apply called before init')
    end if
    call trip_hull_update(this, t, .false.)
    if (this%m .eq. 0) return

    ! Smooth blending between the two current time-dependent sets
    theta0 = t / this%tdt - real(this%ntdt, rp)
    if (theta0 .gt. 0.0_rp) then
       j_old = 3
       j_new = 2
    else
       theta0 = theta0 + 1.0_rp
       j_old = 4
       j_new = 3
    end if
    b = theta0 * theta0 * (3.0_rp - 2.0_rp * theta0)
    c_new = b * this%tdamp
    c_old = (1.0_rp - b) * this%tdamp

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_rzero(this%f%x_d, this%m)
       if (this%tiamp .gt. 0.0_rp) then
          call device_add2s2(this%f%x_d, this%frc(1)%x_d, this%tiamp, this%m)
       end if
       call device_add2s2(this%f%x_d, this%frc(j_old)%x_d, c_old, this%m)
       call device_add2s2(this%f%x_d, this%frc(j_new)%x_d, c_new, this%m)
       call device_col3(this%fx%x_d, this%f%x_d, this%wx%x_d, this%m)
       call device_col3(this%fy%x_d, this%f%x_d, this%wy%x_d, this%m)
       call device_col3(this%fz%x_d, this%f%x_d, this%wz%x_d, this%m)
       call device_inhom_dirichlet_apply_vector(this%mask_d, &
            rhs%items(1)%ptr%x_d, rhs%items(2)%ptr%x_d, &
            rhs%items(3)%ptr%x_d, this%fx%x_d, this%fy%x_d, this%fz%x_d, &
            this%m, glb_cmd_queue)
    else
       do k = 1, this%m
          this%f%x(k) = c_old * this%frc(j_old)%x(k) + &
               c_new * this%frc(j_new)%x(k)
          if (this%tiamp .gt. 0.0_rp) then
             this%f%x(k) = this%f%x(k) + this%tiamp * this%frc(1)%x(k)
          end if
          idx = this%mask(k)
          rhs%items(1)%ptr%x(idx,1,1,1) = rhs%items(1)%ptr%x(idx,1,1,1) + &
               this%f%x(k) * this%wx%x(k)
          rhs%items(2)%ptr%x(idx,1,1,1) = rhs%items(2)%ptr%x(idx,1,1,1) + &
               this%f%x(k) * this%wy%x(k)
          rhs%items(3)%ptr%x(idx,1,1,1) = rhs%items(3)%ptr%x(idx,1,1,1) + &
               this%f%x(k) * this%wz%x(k)
       end do
    end if
  end subroutine trip_hull_apply

  !> Write the forced points to a CSV file, gathered on rank 0: one line per
  !! point with its coordinates, the support weight, the inward unit normal,
  !! the wall distance, the arc length s and the forcing of the newest set
  !! (before the amplitude) at the initial time.
  subroutine trip_hull_write_csv(this, coef, fname)
    type(trip_hull_t), intent(inout) :: this
    type(coef_t), intent(in) :: coef
    character(len=*), intent(in) :: fname
    integer, parameter :: ncol = 10
    real(kind=rp), allocatable :: loc(:,:), glb(:,:)
    integer, allocatable :: cnt(:), displ(:)
    integer :: k, idx, p, ierr, m_glb, unit
    real(kind=rp) :: g
    character(len=LOG_SIZE) :: log_buf

    allocate(loc(ncol, max(this%m, 1)))
    do k = 1, this%m
       idx = this%mask(k)
       g = sqrt(this%wx%x(k)**2 + this%wy%x(k)**2 + this%wz%x(k)**2)
       loc(1, k) = coef%dof%x%x(idx,1,1,1)
       loc(2, k) = coef%dof%y%x(idx,1,1,1)
       loc(3, k) = coef%dof%z%x(idx,1,1,1)
       loc(4, k) = g
       loc(5:7, k) = [this%wx%x(k), this%wy%x(k), this%wz%x(k)] / &
            max(g, tiny(g))
       loc(8, k) = this%d(k)
       loc(9, k) = this%s(k)
       loc(10, k) = this%frc(2)%x(k)
    end do

    allocate(cnt(pe_size), displ(pe_size))
    call MPI_Gather(ncol * this%m, 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, 0, &
         NEKO_COMM, ierr)
    m_glb = 0
    displ = 0
    if (pe_rank .eq. 0) then
       do p = 2, pe_size
          displ(p) = displ(p-1) + cnt(p-1)
       end do
       m_glb = sum(cnt) / ncol
    end if
    allocate(glb(ncol, max(m_glb, 1)))
    call MPI_Gatherv(loc, ncol * this%m, MPI_REAL_PRECISION, glb, cnt, &
         displ, MPI_REAL_PRECISION, 0, NEKO_COMM, ierr)

    if (pe_rank .eq. 0) then
       open(newunit = unit, file = trim(fname), status = 'replace', &
            action = 'write')
       write(unit, '(A)') 'x,y,z,weight,nx,ny,nz,d,s,f'
       do k = 1, m_glb
          write(unit, '(*(ES15.7,:,","))') glb(:, k)
       end do
       close(unit)
       write(log_buf, '(A,I0,A)') 'Check points written to ' // &
            trim(fname) // ' (', m_glb, ' points)'
       call neko_log%message(log_buf)
    end if

    deallocate(loc, glb, cnt, displ)
  end subroutine trip_hull_write_csv

  !> Write the support weight, the weighted normal, the arc length and the
  !! amplitude-free forcing at the initial time to an fld file, to check the
  !! trip line in a viewer before a run. Fields in the file: pressure =
  !! weight, velocity = weight times inward normal, temperature = arc length
  !! s (only where forced), scalar 1 = forcing of the newest set.
  !! @note The file holds the whole mesh and becomes very large for big
  !! meshes; use the CSV output there.
  subroutine trip_hull_write_fld(this, coef, fname)
    type(trip_hull_t), intent(inout) :: this
    type(coef_t), intent(in), target :: coef
    character(len=*), intent(in) :: fname
    type(field_t), target :: fw, fu, fv, fx3, fs, ff
    type(field_list_t) :: flist
    type(fld_file_t) :: writer
    integer :: k, idx

    call fw%init(coef%dof, 'trip_weight')
    call fu%init(coef%dof, 'trip_nx')
    call fv%init(coef%dof, 'trip_ny')
    call fx3%init(coef%dof, 'trip_nz')
    call fs%init(coef%dof, 'trip_s')
    call ff%init(coef%dof, 'trip_f')
    fw%x = 0.0_rp
    fu%x = 0.0_rp
    fv%x = 0.0_rp
    fx3%x = 0.0_rp
    fs%x = 0.0_rp
    ff%x = 0.0_rp
    do k = 1, this%m
       idx = this%mask(k)
       fu%x(idx,1,1,1) = this%wx%x(k)
       fv%x(idx,1,1,1) = this%wy%x(k)
       fx3%x(idx,1,1,1) = this%wz%x(k)
       fw%x(idx,1,1,1) = sqrt(this%wx%x(k)**2 + this%wy%x(k)**2 + &
            this%wz%x(k)**2)
       fs%x(idx,1,1,1) = this%s(k)
       ff%x(idx,1,1,1) = this%frc(2)%x(k)
    end do

    call flist%init(6)
    call flist%assign_to_field(1, fw)
    call flist%assign_to_field(2, fu)
    call flist%assign_to_field(3, fv)
    call flist%assign_to_field(4, fx3)
    call flist%assign_to_field(5, fs)
    call flist%assign_to_field(6, ff)
    call writer%init(fname)
    ! By default fld_file_t writes a field list as scalars s1, s2, ...;
    ! map it to pressure, velocity, temperature and scalar 1 instead
    writer%skip_pressure = .false.
    writer%skip_velocity = .false.
    writer%skip_temperature = .false.
    call writer%write(flist)
    call neko_log%message('Check field written to ' // trim(fname))

    call flist%free()
    call fw%free()
    call fu%free()
    call fv%free()
    call fx3%free()
    call fs%free()
    call ff%free()
  end subroutine trip_hull_write_fld

  !> Free all memory.
  subroutine trip_hull_free(this)
    class(trip_hull_t), intent(inout) :: this
    integer :: j

    if (c_associated(this%mask_d)) then
       call device_unmap(this%mask, this%mask_d)
       call device_unmap(this%wx%x, this%wx%x_d)
       call device_unmap(this%wy%x, this%wy%x_d)
       call device_unmap(this%wz%x, this%wz%x_d)
       call device_unmap(this%f%x, this%f%x_d)
       call device_unmap(this%fx%x, this%fx%x_d)
       call device_unmap(this%fy%x, this%fy%x_d)
       call device_unmap(this%fz%x, this%fz%x_d)
       do j = 1, TRIP_NSET
          call device_unmap(this%frc(j)%x, this%frc(j)%x_d)
       end do
    end if
    if (allocated(this%mask)) deallocate(this%mask)
    if (allocated(this%s)) deallocate(this%s)
    if (allocated(this%d)) deallocate(this%d)
    if (allocated(this%rphs)) deallocate(this%rphs)
    if (allocated(this%th_tab)) deallocate(this%th_tab)
    if (allocated(this%r_tab)) deallocate(this%r_tab)
    if (allocated(this%s_tab)) deallocate(this%s_tab)
    if (allocated(this%wx%x)) deallocate(this%wx%x)
    if (allocated(this%wy%x)) deallocate(this%wy%x)
    if (allocated(this%wz%x)) deallocate(this%wz%x)
    if (allocated(this%f%x)) deallocate(this%f%x)
    if (allocated(this%fx%x)) deallocate(this%fx%x)
    if (allocated(this%fy%x)) deallocate(this%fy%x)
    if (allocated(this%fz%x)) deallocate(this%fz%x)
    do j = 1, TRIP_NSET
       if (allocated(this%frc(j)%x)) deallocate(this%frc(j)%x)
    end do
    this%m = 0
    this%initialized = .false.
  end subroutine trip_hull_free

end module trip_hull
