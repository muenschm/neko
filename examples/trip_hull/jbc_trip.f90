!> User file for the JBC with a trip line around the hull.
!! The trip parameters are read from the object "case.trip_hull" in the case
!! file, see README.md. Compile with
!!   makeneko trip_hull.f90 jbc_trip.f90
module user
  use neko
  use trip_hull, only : trip_hull_t
  implicit none

  type(trip_hull_t) :: tripper

contains

  ! Register user defined functions (see user_intf.f90)
  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    user%initialize => initialize
    user%source_term => source_term
    user%finalize => finalize
  end subroutine user_setup

  !> Set up the trip line once the fluid and its coefficients exist.
  subroutine initialize(time)
    type(time_state_t), intent(in) :: time
    type(json_file) :: params

    call json_get(neko_user_access%case%params, 'case.trip_hull', params)
    call tripper%init(params, neko_user_access%case%fluid%c_Xh, time%t)
  end subroutine initialize

  !> Trip force as a user source term of the fluid.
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
