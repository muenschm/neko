!> Test of trip_hull on the wall-mounted cylinder (zone 7, radius 0.05,
!! axis along y): checks normals, wall distance and arc length of the
!! forced points against the cylinder geometry, then runs a few steps.
module user
  use neko
  use trip_hull, only : trip_hull_t
  implicit none
  type(trip_hull_t) :: tripper
contains
  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    user%initialize => initialize
    user%source_term => source_term
    user%finalize => finalize
  end subroutine user_setup

  subroutine initialize(time)
    type(time_state_t), intent(in) :: time
    type(json_file) :: params
    type(coef_t), pointer :: coef
    type(field_t), target :: f1, f2, f3
    type(field_list_t) :: fl
    integer :: k, idx, ierr
    real(kind=rp) :: x, y, z, r, nrad(3), wn(3), wl, dotmin, dotmax
    real(kind=rp) :: th, s_lin, ds_max, wmax, fmax, smin, smax, rmin, rmax
    real(kind=rp) :: buf(8), gbuf(8)
    character(len=200) :: msg

    coef => neko_user_access%case%fluid%c_Xh
    call json_get(neko_user_access%case%params, 'case.trip_hull', params)
    call tripper%init(params, coef, time%t)

    dotmin = 1.0_rp; dotmax = -1.0_rp; ds_max = 0.0_rp; wmax = 0.0_rp
    smin = 1.0_rp; smax = 0.0_rp; rmin = 1.0e9_rp; rmax = 0.0_rp
    do k = 1, tripper%m
       idx = tripper%mask(k)
       x = coef%dof%x%x(idx,1,1,1); y = coef%dof%y%x(idx,1,1,1)
       z = coef%dof%z%x(idx,1,1,1)
       r = sqrt(x**2 + z**2)
       nrad = [x/r, 0.0_rp, z/r]
       wn = [tripper%wx%x(k), tripper%wy%x(k), tripper%wz%x(k)]
       wl = norm2(wn)
       if (wl .gt. 1e-12_rp) then
          dotmin = min(dotmin, dot_product(wn/wl, nrad))
          dotmax = max(dotmax, dot_product(wn/wl, nrad))
       end if
       wmax = max(wmax, wl)
       ! streamwise axis y -> section plane (b, c) = (z, x); cut on +x
       th = atan2(x, z)
       th = modulo(th - 0.5_rp*pi, 2.0_rp*pi) + 0.5_rp*pi
       s_lin = (th - 0.5_rp*pi) / (2.0_rp*pi)
       ds_max = max(ds_max, min(abs(tripper%s(k) - s_lin), &
            1.0_rp - abs(tripper%s(k) - s_lin)))
       smin = min(smin, tripper%s(k)); smax = max(smax, tripper%s(k))
       rmin = min(rmin, r); rmax = max(rmax, r)
    end do
    buf = [-dotmin, dotmax, ds_max, wmax, -smin, smax, -rmin, rmax]
    call MPI_Allreduce(buf, gbuf, 8, MPI_REAL_PRECISION, MPI_MAX, NEKO_COMM, ierr)
    write(msg, '(A,2F9.5)') 'TEST normal . radial  min/max: ', -gbuf(1), gbuf(2)
    call neko_log%message(msg)
    write(msg, '(A,F9.5)') 'TEST max |s - angle/2pi|: ', gbuf(3)
    call neko_log%message(msg)
    write(msg, '(A,F9.5,A,2F9.5,A,2F9.5)') 'TEST max weight: ', gbuf(4), &
         '  s range: ', -gbuf(5), gbuf(6), '  r range: ', -gbuf(7), gbuf(8)
    call neko_log%message(msg)

    ! Apply once to scratch fields and report the largest force. The fields
    ! are zero on host and device after init; on a device backend apply()
    ! writes to the device arrays, so copy them back before the check. The
    ! value must then agree between the CPU and the GPU build.
    call f1%init(coef%dof, 'a'); call f2%init(coef%dof, 'b'); call f3%init(coef%dof, 'c')
    call fl%init(3)
    call fl%assign_to_field(1, f1); call fl%assign_to_field(2, f2)
    call fl%assign_to_field(3, f3)
    call tripper%apply(fl, time%t)
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call f1%copy_from(DEVICE_TO_HOST, sync = .false.)
       call f2%copy_from(DEVICE_TO_HOST, sync = .false.)
       call f3%copy_from(DEVICE_TO_HOST, sync = .true.)
    end if
    fmax = maxval(sqrt(f1%x**2 + f2%x**2 + f3%x**2))
    call MPI_Allreduce(MPI_IN_PLACE, fmax, 1, MPI_REAL_PRECISION, MPI_MAX, NEKO_COMM, ierr)
    write(msg, '(A,ES12.4)') 'TEST max |force| at t0: ', fmax
    call neko_log%message(msg)
    call fl%free(); call f1%free(); call f2%free(); call f3%free()
  end subroutine initialize

  subroutine source_term(scheme_name, rhs, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: rhs
    type(time_state_t), intent(in) :: time
    if (trim(scheme_name) .ne. 'fluid') return
    call tripper%apply(rhs, time%t)
  end subroutine source_term

  subroutine finalize(time)
    type(time_state_t), intent(in) :: time
    call tripper%free()
  end subroutine finalize
end module user
