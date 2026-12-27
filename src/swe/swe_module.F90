! Shallow-water fluxes (CuteFlow-like): HLLC with dry-bed wave speeds, in the
! face frame (n, t); state per side = (h, u_n, u_t).
module swe_module
  use precision_module
  implicit none

  private
  public :: swe_g, swe_h_dry, swe_hllc, swe_velocity

  real(kind=DOUBLE) :: swe_g = 9.81_DOUBLE
  ! below this depth a cell is dry: zero velocity
  real(kind=DOUBLE) :: swe_h_dry = 1e-6_DOUBLE

contains

  ! Velocity of a conserved state, zero in a dry cell.
  pure function swe_velocity(u) result(v)
    real(kind=DOUBLE), dimension(3), intent(in) :: u
    real(kind=DOUBLE), dimension(2) :: v
    if (u(1) > swe_h_dry) then
      v = u(2:3)/u(1)
    else
      v = 0.0_DOUBLE
    end if
  end function swe_velocity

  ! Toro's HLL/HLLC wave speeds, with the exact dry-front speeds when a side is dry.
  pure subroutine wave_speeds(hl, ul, hr, ur, sl, sr)
    real(kind=DOUBLE), intent(in) :: hl, ul, hr, ur
    real(kind=DOUBLE), intent(out) :: sl, sr
    real(kind=DOUBLE) :: cl, cr, us, cs

    cl = sqrt(swe_g*hl)
    cr = sqrt(swe_g*hr)
    if (hl <= swe_h_dry) then
      sl = ur - 2.0_DOUBLE*cr
      sr = ur + cr
    else if (hr <= swe_h_dry) then
      sl = ul - cl
      sr = ul + 2.0_DOUBLE*cl
    else
      us = 0.5_DOUBLE*(ul + ur) + cl - cr
      cs = 0.5_DOUBLE*(cl + cr) + 0.25_DOUBLE*(ul - ur)
      sl = min(ul - cl, us - cs)
      sr = max(ur + cr, us + cs)
    end if
  end subroutine wave_speeds

  ! HLLC normal flux (mass, normal momentum, tangential momentum).
  pure function swe_hllc(hl, unl, utl, hr, unr, utr) result(f)
    real(kind=DOUBLE), intent(in) :: hl, unl, utl, hr, unr, utr
    real(kind=DOUBLE), dimension(3) :: f
    real(kind=DOUBLE), dimension(2) :: fl, fr, ul, ur, fhll
    real(kind=DOUBLE) :: sl, sr, ss, den

    f = 0.0_DOUBLE
    if (hl <= swe_h_dry .and. hr <= swe_h_dry) return
    call wave_speeds(hl, unl, hr, unr, sl, sr)

    ul = [hl, hl*unl]
    ur = [hr, hr*unr]
    fl = [hl*unl, hl*unl**2 + 0.5_DOUBLE*swe_g*hl**2]
    fr = [hr*unr, hr*unr**2 + 0.5_DOUBLE*swe_g*hr**2]
    if (sl >= 0.0_DOUBLE) then
      fhll = fl
    else if (sr <= 0.0_DOUBLE) then
      fhll = fr
    else
      fhll = (sr*fl - sl*fr + sl*sr*(ur - ul))/(sr - sl)
    end if
    f(1:2) = fhll

    ! contact speed; the tangential velocity is upwinded across it
    den = hr*(unr - sr) - hl*(unl - sl)
    if (abs(den) > 0.0_DOUBLE) then
      ss = (sl*hr*(unr - sr) - sr*hl*(unl - sl))/den
    else
      ss = 0.5_DOUBLE*(unl + unr)
    end if
    if (ss >= 0.0_DOUBLE) then
      f(3) = f(1)*utl
    else
      f(3) = f(1)*utr
    end if
  end function swe_hllc
end module swe_module
