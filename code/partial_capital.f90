! ==============================================================================
! partial_capital.f90
!
! Equilibrium solver for "Arrears, Investment, and the Persistence of Crises"
! (Gabriel Mihalache): sovereign partial default in continuous time, with
! capital accumulation and a quadratic adjustment cost. The model extends the
! endowment model of Sangdong Kim and Gabriel Mihalache, "Debt Capacity and
! the Anatomy of Sovereign Crises".
!
! Upwind finite differences on a grid of debt B, capital K, and log
! productivity z; implicit time steps for the value function and the bond
! price; the ergodic distribution; and a Monte Carlo simulation for moments.
! Defaults are the parameters of the paper; code/solve.py sets every option.
!
! State space: (z, k, B) stored as (nz, nk, nB) with z contiguous in memory.
! Toolchain:   Intel Fortran (ifx) + OpenMP + Intel MKL (BLAS & VSL RNG).
! ==============================================================================

module pd_params_mod
  use, intrinsic :: iso_fortran_env, only: dp => real64, i8 => int64, i1 => int8
  implicit none

  real(dp), parameter :: SQRT5  = sqrt(5.0_dp)
  real(dp), parameter :: INVPHI = (SQRT5 - 1.0_dp) * 0.5_dp
  real(dp), parameter :: NEG_H  = -1.0e30_dp

  type :: ModelParams
    ! Preferences, debt contract, default costs, productivity (Table 1 of the paper)
    real(dp) :: nu        = 2.0_dp
    real(dp) :: r         = log(1.04_dp)
    real(dp) :: lam       = log(1.04_dp)
    real(dp) :: rho       = 0.05309786604373105_dp
    real(dp) :: delta     = -log(0.88_dp)
    real(dp) :: kappa     = 0.7_dp
    real(dp) :: g0        = 0.031811663440375344_dp
    real(dp) :: g1        = 3.653321936240816_dp
    real(dp) :: g2        = 0.04021829497103916_dp
    real(dp) :: ztilde    = -0.34324757463625893_dp
    real(dp) :: rho_z     = 0.7948205742340414_dp
    real(dp) :: sig_eps   = 0.059799819170148795_dp
    real(dp) :: mu        = 0.0_dp
    real(dp) :: sigma     = 0.0_dp
    real(dp) :: sd_z      = 0.0_dp
    real(dp) :: n_sd      = 2.5_dp

    ! Underwriting standard (with a band over which it phases in) & numerical bounds
    real(dp) :: q_floor   = 0.4_dp
    real(dp) :: q_band    = 0.03_dp
    real(dp) :: l_band    = 0.10_dp
    real(dp) :: cmin_frac = 0.05_dp
    real(dp) :: F_min     = 0.10_dp
    real(dp) :: SB_cap    = 10.0_dp
    real(dp) :: gk_cap    = 1.0_dp

    ! Capital & production
    real(dp) :: alpha     = 0.32_dp
    real(dp) :: delta_k   = 0.10_dp
    real(dp) :: chi       = 1.8287655469151465_dp
    real(dp) :: k_star    = 0.0_dp
    real(dp) :: A_prod    = 0.0_dp

    ! Grid & solver settings
    integer  :: nB        = 81
    integer  :: nk        = 41
    integer  :: nz        = 33
    real(dp) :: B_min     = 0.0_dp
    real(dp) :: B_max     = 1.0_dp
    real(dp) :: k_min     = 0.6270498895953158_dp
    real(dp) :: k_max     = 5.016399116762527_dp

    real(dp) :: dt0       = 0.04_dp
    real(dp) :: dt_grow   = 1.04_dp
    real(dp) :: dt_max    = 0.20_dp
    real(dp) :: dt_q_max  = 0.0_dp
    real(dp) :: q_relax   = 1.0_dp
    real(dp) :: tolV      = 1.0e-6_dp
    real(dp) :: tolq      = 1.0e-6_dp
    integer  :: maxit     = 20000
    integer  :: n_golden  = 28
    integer  :: print_every = 100

    ! Monte Carlo simulation settings
    integer  :: n_paths   = 16
    integer  :: T_years   = 25000
    integer  :: burn_years = 1000
    integer  :: steps_per_year = 100
    integer  :: seed      = 1

    character(len=256) :: out_dir = 'solution'
  end type ModelParams

contains

  subroutine finalize_params(p)
    type(ModelParams), intent(inout) :: p
    p%mu     = -log(p%rho_z)
    p%sd_z   = p%sig_eps / sqrt(1.0_dp - p%rho_z * p%rho_z)
    p%sigma  = p%sd_z * sqrt(2.0_dp * p%mu)
    p%k_star = p%alpha / (p%rho + p%delta_k)
    p%A_prod = p%k_star ** (-p%alpha)
  end subroutine finalize_params

  pure real(dp) function u_fn(c, nu)
    real(dp), intent(in) :: c, nu
    if (abs(nu - 1.0_dp) < 1.0e-14_dp) then
      u_fn = log(c)
    else
      u_fn = (c ** (1.0_dp - nu)) / (1.0_dp - nu)
    end if
  end function u_fn

  ! Fixed default cost as a function of log productivity z: F = 1 - g2 (e^z - y*) above y* = e^ztilde
  pure real(dp) function F_fix_level(z, g2, ztilde, F_min)
    real(dp), intent(in) :: z, g2, ztilde, F_min
    real(dp) :: v
    if (z >= ztilde) then
      v = 1.0_dp - g2 * (exp(z) - exp(ztilde))
      F_fix_level = max(v, F_min)
    else
      F_fix_level = 1.0_dp
    end if
  end function F_fix_level

  pure real(dp) function phi_fn(d, Ff, g0, g1)
    real(dp), intent(in) :: d, Ff, g0, g1
    if (d <= 0.0_dp) then
      phi_fn = 1.0_dp
    else
      phi_fn = (1.0_dp - g0 * (d ** g1)) * Ff
    end if
  end function phi_fn

  pure subroutine issue_cap(q, qf, band, lband, capped, Lq)
    real(dp), intent(in)  :: q, qf, band, lband
    logical,  intent(out) :: capped
    real(dp), intent(out) :: Lq
    real(dp) :: w
    if (q < qf) then
      capped = .true.
      Lq = 0.0_dp
    else if (band > 0.0_dp .and. qf > 0.0_dp .and. q < qf + band) then
      w = (q - qf) / band
      capped = .true.
      Lq = lband * w / (1.0_dp - w)
    else
      capped = .false.
      Lq = 0.0_dp
    end if
  end subroutine issue_cap

end module pd_params_mod


module pd_policy_mod
  use, intrinsic :: iso_fortran_env, only: dp => real64, i1 => int8
  use pd_params_mod
  implicit none
contains

  pure subroutine best_Sk_fixed_SB(SB_fix, R, q, kv, cmin, Vk, nu, chi, Sk_lo, Sk_hi, H_out, Sk_out, c_out)
    real(dp), intent(in)  :: SB_fix, R, q, kv, cmin, Vk, nu, chi, Sk_lo, Sk_hi
    real(dp), intent(out) :: H_out, Sk_out, c_out

    real(dp) :: M, inv_k, chi_k, p_lo, disc, Sk_cap, a, b, x, x_new
    real(dp) :: ca, cb, ga, gb, cx, gx, gpx, factor, c_nu, step
    integer  :: it

    M = R + q * SB_fix
    inv_k = 1.0_dp / kv
    chi_k = chi * inv_k

    ! Check lower endpoint feasibility
    p_lo = Sk_lo + 0.5_dp * chi_k * Sk_lo * Sk_lo
    if (M - p_lo < cmin - 1.0e-14_dp) then
      H_out = NEG_H; Sk_out = 0.0_dp; c_out = cmin
      return
    end if

    ! Upper bound from c(Sk) >= cmin: 0.5*chi_k*Sk^2 + Sk <= M - cmin
    disc = 1.0_dp + 2.0_dp * chi_k * (M - cmin)
    if (disc < 0.0_dp) then
      H_out = NEG_H; Sk_out = 0.0_dp; c_out = cmin
      return
    end if
    Sk_cap = (sqrt(disc) - 1.0_dp) / chi_k

    a = Sk_lo
    b = min(Sk_hi, Sk_cap)
    if (a > b + 1.0e-14_dp) then
      H_out = NEG_H; Sk_out = 0.0_dp; c_out = cmin
      return
    end if
    if (b < a) b = a

    if (b - a <= 1.0e-14_dp) then
      x = 0.5_dp * (a + b)
      cx = max(cmin, M - x - 0.5_dp * chi_k * x * x)
      H_out = u_fn(cx, nu) + SB_fix * 0.0_dp + x * Vk  ! SB_fix*VB added by caller
      Sk_out = x; c_out = cx
      return
    end if

    ! Strictly decreasing derivative g(Sk) = -c(Sk)^(-nu) * (1 + chi_k * Sk) + Vk
    ca = max(cmin, M - a - 0.5_dp * chi_k * a * a)
    ga = -(ca ** (-nu)) * (1.0_dp + chi_k * a) + Vk
    if (ga <= 0.0_dp) then
      Sk_out = a; c_out = ca
      H_out = u_fn(ca, nu) + a * Vk
      return
    end if

    cb = max(cmin, M - b - 0.5_dp * chi_k * b * b)
    gb = -(cb ** (-nu)) * (1.0_dp + chi_k * b) + Vk
    if (gb >= 0.0_dp) then
      Sk_out = b; c_out = cb
      H_out = u_fn(cb, nu) + b * Vk
      return
    end if

    ! Safeguarded Newton-bisection on (a, b) with ga > 0 > gb
    x = 0.5_dp * (a + b)
    do it = 1, 30
      cx = M - x - 0.5_dp * chi_k * x * x
      if (cx <= cmin * 0.5_dp) cx = cmin * 0.5_dp
      factor = 1.0_dp + chi_k * x
      c_nu = cx ** (-nu)
      gx = -c_nu * factor + Vk
      if (abs(gx) < 1.0e-13_dp .or. (b - a) < 1.0e-13_dp * (1.0_dp + abs(x))) exit

      if (gx > 0.0_dp) then
        a = x
      else
        b = x
      end if

      gpx = -nu * (c_nu / cx) * factor * factor - c_nu * chi_k
      if (gpx < -1.0e-30_dp) then
        step = gx / gpx
        x_new = x - step
      else
        x_new = 0.5_dp * (a + b)
      end if

      if (x_new <= a .or. x_new >= b) then
        x = 0.5_dp * (a + b)
      else
        x = x_new
      end if
    end do

    cx = max(cmin, M - x - 0.5_dp * chi_k * x * x)
    Sk_out = x; c_out = cx
    H_out = u_fn(cx, nu) + x * Vk
  end subroutine best_Sk_fixed_SB


  pure subroutine best_Sk_Sb_given_d(d, VB, Vk, q, B, kv, ypot, Ff, p, modeB, modek, H_out, SB_out, Sk_out, c_out)
    real(dp),          intent(in)  :: d, VB, Vk, q, B, kv, ypot, Ff
    type(ModelParams), intent(in)  :: p
    integer,           intent(in)  :: modeB, modek
    real(dp),          intent(out) :: H_out, SB_out, Sk_out, c_out

    real(dp) :: ph, coupon, ad, R, cmin, Lq
    real(dp) :: Sk_lo, Sk_hi, SB_lo, SB_hi
    real(dp) :: c_int, Q_tob, Sk_int, SB_int, chi_k
    real(dp) :: H1, Sk1, c1, Hbest, SBbest, Skbest, cbest
    real(dp) :: p_min, p_max, disc_lo, disc_hi, a_c, b_c, Sk_cand, SB_cand, Hc
    logical  :: capped

    H_out  = NEG_H
    SB_out = 0.0_dp
    Sk_out = 0.0_dp
    c_out  = p%cmin_frac * ypot

    if (q <= 1.0e-14_dp) return

    coupon = p%delta + p%lam
    ph     = phi_fn(d, Ff, p%g0, p%g1)
    ad     = (p%delta - p%kappa * coupon * d) * B
    R      = ph * ypot - p%delta_k * kv - (1.0_dp - d) * coupon * B + q * ad
    cmin   = p%cmin_frac * ypot
    chi_k  = p%chi / kv

    call issue_cap(q, p%q_floor, p%q_band, p%l_band, capped, Lq)

    ! Admissible Sk box (keep marginal investment cost 1 + (chi/k)*Sk > 0)
    Sk_lo = max(-p%gk_cap * kv, -kv / p%chi + 1.0e-9_dp)
    Sk_hi = p%gk_cap * kv
    if (modek == 1) then
      Sk_lo = max(0.0_dp, Sk_lo)
    else if (modek == -1) then
      Sk_hi = min(0.0_dp, Sk_hi)
    else if (modek == 0) then
      Sk_lo = 0.0_dp
      Sk_hi = 0.0_dp
    end if
    if (Sk_lo > Sk_hi) return

    ! Admissible SB box
    SB_lo = -p%SB_cap
    SB_hi =  p%SB_cap
    if (capped) SB_hi = min(SB_hi, Lq - ad)
    if (modeB == 1) then
      SB_lo = max(0.0_dp, SB_lo)
    else if (modeB == -1) then
      SB_hi = min(0.0_dp, SB_hi)
    else if (modeB == 0) then
      if (capped .and. ad > Lq + 1.0e-14_dp) return
      SB_lo = 0.0_dp
      SB_hi = 0.0_dp
    end if
    if (SB_lo > SB_hi) return

    ! Case 1: fixed SB (e.g., modeB == 0 or collapsed interval)
    if (SB_hi - SB_lo <= 1.0e-14_dp) then
      SB_cand = 0.5_dp * (SB_lo + SB_hi)
      call best_Sk_fixed_SB(SB_cand, R, q, kv, cmin, Vk, p%nu, p%chi, Sk_lo, Sk_hi, H1, Sk1, c1)
      if (H1 > -1.0e29_dp) then
        H_out  = H1 + SB_cand * VB
        SB_out = SB_cand
        Sk_out = Sk1
        c_out  = c1
      end if
      return
    end if

    ! Case 2: Try the interior SB optimum, from the first-order conditions
    if (VB < -1.0e-15_dp) then
      c_int = (-VB / q) ** (-1.0_dp / p%nu)
      if (c_int > cmin) then
        Q_tob  = (q * Vk) / (-VB)
        Sk_int = min(max((kv / p%chi) * (Q_tob - 1.0_dp), Sk_lo), Sk_hi)
        SB_int = (c_int - R + Sk_int + 0.5_dp * chi_k * Sk_int * Sk_int) / q
        if (SB_int >= SB_lo .and. SB_int <= SB_hi) then
          H_out  = u_fn(c_int, p%nu) + SB_int * VB + Sk_int * Vk
          SB_out = SB_int
          Sk_out = Sk_int
          c_out  = c_int
          return
        else if (SB_int > SB_hi) then
          ! Concavity: optimum is on SB = SB_hi (or c = cmin if infeasible)
          call best_Sk_fixed_SB(SB_hi, R, q, kv, cmin, Vk, p%nu, p%chi, Sk_lo, Sk_hi, H1, Sk1, c1)
          if (H1 > -1.0e29_dp) then
            H_out  = H1 + SB_hi * VB
            SB_out = SB_hi
            Sk_out = Sk1
            c_out  = c1
            return
          end if
        else
          ! SB_int < SB_lo: optimum is on SB = SB_lo (or c = cmin if infeasible)
          call best_Sk_fixed_SB(SB_lo, R, q, kv, cmin, Vk, p%nu, p%chi, Sk_lo, Sk_hi, H1, Sk1, c1)
          if (H1 > -1.0e29_dp) then
            H_out  = H1 + SB_lo * VB
            SB_out = SB_lo
            Sk_out = Sk1
            c_out  = c1
            return
          end if
        end if
      end if
    end if

    ! Case 3: Optimum lies on one of the three active boundaries of the feasible set
    Hbest = NEG_H; SBbest = 0.0_dp; Skbest = 0.0_dp; cbest = cmin

    ! Boundary 3a: SB = SB_hi
    call best_Sk_fixed_SB(SB_hi, R, q, kv, cmin, Vk, p%nu, p%chi, Sk_lo, Sk_hi, H1, Sk1, c1)
    if (H1 > -1.0e29_dp) then
      H1 = H1 + SB_hi * VB
      if (H1 > Hbest) then
        Hbest = H1; SBbest = SB_hi; Skbest = Sk1; cbest = c1
      end if
    end if

    ! Boundary 3b: SB = SB_lo
    call best_Sk_fixed_SB(SB_lo, R, q, kv, cmin, Vk, p%nu, p%chi, Sk_lo, Sk_hi, H1, Sk1, c1)
    if (H1 > -1.0e29_dp) then
      H1 = H1 + SB_lo * VB
      if (H1 > Hbest) then
        Hbest = H1; SBbest = SB_lo; Skbest = Sk1; cbest = c1
      end if
    end if

    ! Boundary 3c: Consumption floor c = cmin
    p_min = q * SB_lo + R - cmin
    p_max = q * SB_hi + R - cmin
    disc_hi = 1.0_dp + 2.0_dp * chi_k * p_max
    if (disc_hi >= 0.0_dp) then
      b_c = min(Sk_hi, (sqrt(disc_hi) - 1.0_dp) / chi_k)
      disc_lo = 1.0_dp + 2.0_dp * chi_k * p_min
      if (disc_lo >= 0.0_dp) then
        a_c = max(Sk_lo, (sqrt(disc_lo) - 1.0_dp) / chi_k)
      else
        a_c = Sk_lo
      end if
      if (a_c <= b_c + 1.0e-14_dp) then
        if (b_c < a_c) b_c = a_c
        ! Check a_c, b_c, and interior quadratic peak if VB < 0
        Sk_cand = a_c
        SB_cand = min(max((cmin - R + Sk_cand + 0.5_dp * chi_k * Sk_cand * Sk_cand) / q, SB_lo), SB_hi)
        Hc = u_fn(cmin, p%nu) + SB_cand * VB + Sk_cand * Vk
        if (Hc > Hbest) then
          Hbest = Hc; SBbest = SB_cand; Skbest = Sk_cand; cbest = cmin
        end if

        Sk_cand = b_c
        SB_cand = min(max((cmin - R + Sk_cand + 0.5_dp * chi_k * Sk_cand * Sk_cand) / q, SB_lo), SB_hi)
        Hc = u_fn(cmin, p%nu) + SB_cand * VB + Sk_cand * Vk
        if (Hc > Hbest) then
          Hbest = Hc; SBbest = SB_cand; Skbest = Sk_cand; cbest = cmin
        end if

        if (VB < -1.0e-15_dp) then
          Sk_cand = min(max((kv / p%chi) * ((q * Vk) / (-VB) - 1.0_dp), a_c), b_c)
          SB_cand = min(max((cmin - R + Sk_cand + 0.5_dp * chi_k * Sk_cand * Sk_cand) / q, SB_lo), SB_hi)
          Hc = u_fn(cmin, p%nu) + SB_cand * VB + Sk_cand * Vk
          if (Hc > Hbest) then
            Hbest = Hc; SBbest = SB_cand; Skbest = Sk_cand; cbest = cmin
          end if
        end if
      end if
    end if

    H_out  = Hbest
    SB_out = SBbest
    Sk_out = Skbest
    c_out  = cbest
  end subroutine best_Sk_Sb_given_d


  pure subroutine best_node_3d(VB, Vk, q, B, kv, ypot, Ff, p, modeB, modek, H_out, SB_out, Sk_out, c_out, d_out)
    real(dp),          intent(in)  :: VB, Vk, q, B, kv, ypot, Ff
    type(ModelParams), intent(in)  :: p
    integer,           intent(in)  :: modeB, modek
    real(dp),          intent(out) :: H_out, SB_out, Sk_out, c_out, d_out

    real(dp) :: Hb, SBb, Skb, cb, db
    real(dp) :: H1, SB1, Sk1, c1, rhs, dc, ad, Lq, cmin
    real(dp) :: a, b_hi, x1, x2, f1, f2, dg, dummyS, dummySk, dummyC
    logical  :: capped
    integer  :: it

    ! 1. d = 0 candidate
    call best_Sk_Sb_given_d(0.0_dp, VB, Vk, q, B, kv, ypot, Ff, p, modeB, modek, Hb, SBb, Skb, cb)
    db = 0.0_dp
    if (B <= 0.0_dp) then
      H_out = Hb; SB_out = SBb; Sk_out = Skb; c_out = cb; d_out = db
      return
    end if

    cmin = p%cmin_frac * ypot
    call issue_cap(q, p%q_floor, p%q_band, p%l_band, capped, Lq)

    ! 2. Closed-form interior default intensity (Proposition 1)
    if (p%g1 > 1.0_dp) then
      rhs = (1.0_dp - p%kappa * q) * (p%delta + p%lam) * B / (p%g0 * p%g1 * Ff * ypot)
      if (rhs > 0.0_dp) then
        dc = rhs ** (1.0_dp / (p%g1 - 1.0_dp))
        if (dc < 1.0_dp) then
          call best_Sk_Sb_given_d(dc, VB, Vk, q, B, kv, ypot, Ff, p, modeB, modek, H1, SB1, Sk1, c1)
          if (H1 > -1.0e29_dp .and. c1 > cmin * (1.0_dp + 1.0e-10_dp)) then
            ad = (p%delta - p%kappa * (p%delta + p%lam) * dc) * B
            if ((.not. capped) .or. SB1 < Lq - ad - 1.0e-12_dp) then
              if (H1 > Hb) then
                H_out = H1; SB_out = SB1; Sk_out = Sk1; c_out = c1; d_out = dc
              else
                H_out = Hb; SB_out = SBb; Sk_out = Skb; c_out = cb; d_out = db
              end if
              return
            end if
          end if
        end if
      end if
    end if

    ! 3. Fallback: golden-section search on (0, 1] when standard or cmin binds or dc >= 1
    a    = 1.0e-9_dp
    b_hi = 1.0_dp
    x1   = b_hi - INVPHI * (b_hi - a)
    x2   = a    + INVPHI * (b_hi - a)
    call best_Sk_Sb_given_d(x1, VB, Vk, q, B, kv, ypot, Ff, p, modeB, modek, f1, dummyS, dummySk, dummyC)
    call best_Sk_Sb_given_d(x2, VB, Vk, q, B, kv, ypot, Ff, p, modeB, modek, f2, dummyS, dummySk, dummyC)
    do it = 1, p%n_golden
      if (f1 <= f2) then
        a  = x1
        x1 = x2; f1 = f2
        x2 = a + INVPHI * (b_hi - a)
        call best_Sk_Sb_given_d(x2, VB, Vk, q, B, kv, ypot, Ff, p, modeB, modek, f2, dummyS, dummySk, dummyC)
      else
        b_hi = x2
        x2 = x1; f2 = f1
        x1 = b_hi - INVPHI * (b_hi - a)
        call best_Sk_Sb_given_d(x1, VB, Vk, q, B, kv, ypot, Ff, p, modeB, modek, f1, dummyS, dummySk, dummyC)
      end if
    end do

    dg = 0.5_dp * (a + b_hi)
    call best_Sk_Sb_given_d(dg, VB, Vk, q, B, kv, ypot, Ff, p, modeB, modek, H1, SB1, Sk1, c1)
    if (H1 > Hb) then
      Hb = H1; SBb = SB1; Skb = Sk1; cb = c1; db = dg
    end if

    ! 4. Explicit check at d = 1
    call best_Sk_Sb_given_d(1.0_dp, VB, Vk, q, B, kv, ypot, Ff, p, modeB, modek, H1, SB1, Sk1, c1)
    if (H1 > Hb) then
      Hb = H1; SBb = SB1; Skb = Sk1; cb = c1; db = 1.0_dp
    end if

    ! 5. Explicit check at clamped closed-form interior d
    if (p%g1 > 1.0_dp) then
      rhs = (1.0_dp - p%kappa * q) * (p%delta + p%lam) * B / (p%g0 * p%g1 * Ff * ypot)
      if (rhs > 0.0_dp) then
        dc = min(1.0_dp, rhs ** (1.0_dp / (p%g1 - 1.0_dp)))
        call best_Sk_Sb_given_d(dc, VB, Vk, q, B, kv, ypot, Ff, p, modeB, modek, H1, SB1, Sk1, c1)
        if (H1 > Hb) then
          Hb = H1; SBb = SB1; Skb = Sk1; cb = c1; db = dc
        end if
      end if
    end if

    H_out = Hb; SB_out = SBb; Sk_out = Skb; c_out = cb; d_out = db
  end subroutine best_node_3d




  ! Policies at every node, given V and q: central differences of V in the interior, one-sided at the edges
  subroutine compute_policies_central_3d(V, q, Bg, kg, ypot, Ffix, p, dB, dk, &
                                         SB, Sk, c, d, u)
    real(dp),          intent(in)  :: V(:,:,:), q(:,:,:), Bg(:), kg(:), ypot(:,:), Ffix(:,:)
    type(ModelParams), intent(in)  :: p
    real(dp),          intent(in)  :: dB, dk
    real(dp),          intent(out) :: SB(:,:,:), Sk(:,:,:), c(:,:,:), d(:,:,:), u(:,:,:)

    integer :: nB, nk, nz, i, l, j, mB, mk
    real(dp) :: inv_dB, inv_2dB, inv_dk, inv_2dk, VB_use, Vk_use
    real(dp) :: H1, SB1, Sk1, c1, d1, Bv, kv, qv, yv, Ffv

    nz = size(V, 1); nk = size(V, 2); nB = size(V, 3)
    inv_dB  = 1.0_dp / dB
    inv_2dB = 0.5_dp / dB
    inv_dk  = 1.0_dp / dk
    inv_2dk = 0.5_dp / dk

    !$omp parallel do collapse(2) schedule(static) &
    !$omp private(i,l,j,mB,mk,VB_use,Vk_use,H1,SB1,Sk1,c1,d1,Bv,kv,qv,yv,Ffv)
    do i = 1, nB
      do l = 1, nk
        Bv = Bg(i)
        kv = kg(l)
        do j = 1, nz
          qv  = q(j, l, i)
          yv  = ypot(j, l)
          Ffv = Ffix(j, l)

          if (i == 1) then
            VB_use = (V(j, l, 2) - V(j, l, 1)) * inv_dB
            mB = 1
          else if (i == nB) then
            VB_use = (V(j, l, nB) - V(j, l, nB-1)) * inv_dB
            mB = -1
          else
            VB_use = (V(j, l, i+1) - V(j, l, i-1)) * inv_2dB
            mB = 2
          end if

          if (l == 1) then
            Vk_use = (V(j, 2, i) - V(j, 1, i)) * inv_dk
            mk = 1
          else if (l == nk) then
            Vk_use = (V(j, nk, i) - V(j, nk-1, i)) * inv_dk
            mk = -1
          else
            Vk_use = (V(j, l+1, i) - V(j, l-1, i)) * inv_2dk
            mk = 2
          end if

          call best_node_3d(VB_use, Vk_use, qv, Bv, kv, yv, Ffv, p, mB, mk, H1, SB1, Sk1, c1, d1)

          if (H1 < -1.0e29_dp) then
            SB1 = 0.0_dp; Sk1 = 0.0_dp; d1 = 1.0_dp
            c1  = max(p%cmin_frac * yv, phi_fn(1.0_dp, Ffv, p%g0, p%g1) * yv - p%delta_k * kv)
          end if

          SB(j, l, i) = SB1
          Sk(j, l, i) = Sk1
          c(j, l, i)  = c1
          d(j, l, i)  = d1
          u(j, l, i)  = u_fn(c1, p%nu)
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine compute_policies_central_3d

end module pd_policy_mod


module pd_linear_mod
  use, intrinsic :: iso_fortran_env, only: dp => real64
  implicit none
contains

  ! Compute max-norm residuals of:
  !   RV = rho * V - u - A(SB, Sk) V
  !   Rq = xi(d) * q - (1 - d)*(delta + lam) - A(SB, Sk) q
  subroutine compute_residuals_3d(V, q, u, d, SB, Sk, zup, zdn, dB, dk, &
                                  rho, r, delta, lam, kappa, rV, rq)
    real(dp), intent(in)  :: V(:,:,:), q(:,:,:), u(:,:,:), d(:,:,:), SB(:,:,:), Sk(:,:,:)
    real(dp), intent(in)  :: zup(:), zdn(:), dB, dk, rho, r, delta, lam, kappa
    real(dp), intent(out) :: rV, rq

    integer  :: nz, nk, nB, i, l, j
    real(dp) :: inv_dB, inv_dk, coupon, spB, smB, spk, smk, AV, Aq, xi, rv_loc, rq_loc

    nz = size(V, 1); nk = size(V, 2); nB = size(V, 3)
    inv_dB = 1.0_dp / dB
    inv_dk = 1.0_dp / dk
    coupon = delta + lam
    rV = 0.0_dp
    rq = 0.0_dp

    !$omp parallel do collapse(2) schedule(static) reduction(max: rV, rq) &
    !$omp private(i,l,j,spB,smB,spk,smk,AV,Aq,xi,rv_loc,rq_loc)
    do i = 1, nB
      do l = 1, nk
        do j = 1, nz
          spB = max(SB(j, l, i), 0.0_dp) * inv_dB
          smB = max(-SB(j, l, i), 0.0_dp) * inv_dB
          spk = max(Sk(j, l, i), 0.0_dp) * inv_dk
          smk = max(-Sk(j, l, i), 0.0_dp) * inv_dk

          AV = -(spB + smB + spk + smk + zup(j) + zdn(j)) * V(j, l, i)
          Aq = -(spB + smB + spk + smk + zup(j) + zdn(j)) * q(j, l, i)
          if (i < nB) then
            AV = AV + spB * V(j, l, i+1)
            Aq = Aq + spB * q(j, l, i+1)
          end if
          if (i > 1) then
            AV = AV + smB * V(j, l, i-1)
            Aq = Aq + smB * q(j, l, i-1)
          end if
          if (l < nk) then
            AV = AV + spk * V(j, l+1, i)
            Aq = Aq + spk * q(j, l+1, i)
          end if
          if (l > 1) then
            AV = AV + smk * V(j, l-1, i)
            Aq = Aq + smk * q(j, l-1, i)
          end if
          if (j < nz) then
            AV = AV + zup(j) * V(j+1, l, i)
            Aq = Aq + zup(j) * q(j+1, l, i)
          end if
          if (j > 1) then
            AV = AV + zdn(j) * V(j-1, l, i)
            Aq = Aq + zdn(j) * q(j-1, l, i)
          end if

          rv_loc = abs(rho * V(j, l, i) - u(j, l, i) - AV)
          xi     = r + delta - kappa * coupon * d(j, l, i)
          rq_loc = abs(xi * q(j, l, i) - (1.0_dp - d(j, l, i)) * coupon - Aq)

          if (rv_loc > rV) rV = rv_loc
          if (rq_loc > rq) rq = rq_loc
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine compute_residuals_3d


  ! Solve [diag(cc) - A(SB, Sk)] x = b in-place by OpenMP Red-Black checkerboard
  ! line Gauss-Seidel along contiguous z-fibers (exact Thomas solve, 2 barriers/pass).
  subroutine line_sweep_3d(cc_scalar, cc_arr, use_arr, SB, Sk, zup, zdn, dB, dk, b, x, tol, maxpass, passes, res_out)
    real(dp), intent(in)    :: cc_scalar
    real(dp), intent(in)    :: cc_arr(:,:,:)
    logical,  intent(in)    :: use_arr
    real(dp), intent(in)    :: SB(:,:,:), Sk(:,:,:), zup(:), zdn(:), dB, dk, b(:,:,:), tol
    real(dp), intent(inout) :: x(:,:,:)
    integer,  intent(in)    :: maxpass
    integer,  intent(out)   :: passes
    real(dp), intent(out)   :: res_out

    integer  :: nz, nk, nB, it, color, i, l, l_start, j
    real(dp) :: inv_dB, inv_dk, spB, smB, spk, smk, cc_val, r_val, den, res_max
    real(dp), allocatable :: dg(:), rhs(:), cp(:)

    nz = size(x, 1); nk = size(x, 2); nB = size(x, 3)
    inv_dB = 1.0_dp / dB
    inv_dk = 1.0_dp / dk
    passes = maxpass
    res_out = 1.0e30_dp

    !$omp parallel private(dg, rhs, cp, it, color, i, l, l_start, j, spB, smB, spk, smk, cc_val, r_val, den)
    allocate(dg(nz), rhs(nz), cp(nz))

    do it = 1, maxpass
      do color = 0, 1
        !$omp do schedule(static)
        do i = 1, nB
          l_start = 1 + mod(i + color, 2)
          do l = l_start, nk, 2
            do j = 1, nz
              spB = max(SB(j, l, i), 0.0_dp) * inv_dB
              smB = max(-SB(j, l, i), 0.0_dp) * inv_dB
              spk = max(Sk(j, l, i), 0.0_dp) * inv_dk
              smk = max(-Sk(j, l, i), 0.0_dp) * inv_dk
              if (use_arr) then
                cc_val = cc_arr(j, l, i)
              else
                cc_val = cc_scalar
              end if
              dg(j) = cc_val + spB + smB + spk + smk + zup(j) + zdn(j)
              r_val = b(j, l, i)
              if (i < nB) r_val = r_val + spB * x(j, l, i+1)
              if (i > 1)  r_val = r_val + smB * x(j, l, i-1)
              if (l < nk) r_val = r_val + spk * x(j, l+1, i)
              if (l > 1)  r_val = r_val + smk * x(j, l-1, i)
              rhs(j) = r_val
            end do
            cp(1)  = -zup(1) / dg(1)
            rhs(1) = rhs(1) / dg(1)
            do j = 2, nz
              den    = dg(j) + zdn(j) * cp(j-1)
              cp(j)  = -zup(j) / den
              rhs(j) = (rhs(j) + zdn(j) * rhs(j-1)) / den
            end do
            x(nz, l, i) = rhs(nz)
            do j = nz - 1, 1, -1
              x(j, l, i) = rhs(j) - cp(j) * x(j+1, l, i)
            end do
          end do
        end do
        !$omp end do
      end do

      ! Check infinity-norm residual every 2 passes (or on pass 1)
      if (it == 1 .or. mod(it, 2) == 0 .or. it == maxpass) then
        !$omp single
        res_max = 0.0_dp
        !$omp end single
        !$omp do collapse(2) schedule(static) reduction(max: res_max)
        do i = 1, nB
          do l = 1, nk
            do j = 1, nz
              spB = max(SB(j, l, i), 0.0_dp) * inv_dB
              smB = max(-SB(j, l, i), 0.0_dp) * inv_dB
              spk = max(Sk(j, l, i), 0.0_dp) * inv_dk
              smk = max(-Sk(j, l, i), 0.0_dp) * inv_dk
              if (use_arr) then
                cc_val = cc_arr(j, l, i)
              else
                cc_val = cc_scalar
              end if
              r_val = (cc_val + spB + smB + spk + smk + zup(j) + zdn(j)) * x(j, l, i) - b(j, l, i)
              if (i < nB) r_val = r_val - spB * x(j, l, i+1)
              if (i > 1)  r_val = r_val - smB * x(j, l, i-1)
              if (l < nk) r_val = r_val - spk * x(j, l+1, i)
              if (l > 1)  r_val = r_val - smk * x(j, l-1, i)
              if (j < nz) r_val = r_val - zup(j) * x(j+1, l, i)
              if (j > 1)  r_val = r_val - zdn(j) * x(j-1, l, i)
              if (abs(r_val) > res_max) res_max = abs(r_val)
            end do
          end do
        end do
        !$omp end do
        !$omp single
        res_out = res_max
        if (res_max < tol) passes = it
        !$omp end single
        if (res_max < tol) exit
      end if
    end do

    deallocate(dg, rhs, cp)
    !$omp end parallel
  end subroutine line_sweep_3d


  ! Compute exact adjoint residual: r_inf = max|A^T g|, r_l2 = ||A^T g||_2 (via MKL dnrm2)
  subroutine adjoint_residual_3d(g, SB, Sk, zup, zdn, dB, dk, r_inf, r_l2)
    real(dp), intent(in)  :: g(:,:,:), SB(:,:,:), Sk(:,:,:), zup(:), zdn(:), dB, dk
    real(dp), intent(out) :: r_inf, r_l2

    real(dp), external :: dnrm2
    real(dp), allocatable :: Ag(:,:,:)
    integer  :: nz, nk, nB, i, l, j, Ntot
    real(dp) :: inv_dB, inv_dk, diag_v, val

    nz = size(g, 1); nk = size(g, 2); nB = size(g, 3)
    Ntot = nz * nk * nB
    inv_dB = 1.0_dp / dB
    inv_dk = 1.0_dp / dk
    allocate(Ag(nz, nk, nB))

    r_inf = 0.0_dp
    !$omp parallel do collapse(2) schedule(static) reduction(max: r_inf) &
    !$omp private(i,l,j,diag_v,val)
    do i = 1, nB
      do l = 1, nk
        do j = 1, nz
          diag_v = (max(SB(j,l,i), 0.0_dp) + max(-SB(j,l,i), 0.0_dp)) * inv_dB &
                 + (max(Sk(j,l,i), 0.0_dp) + max(-Sk(j,l,i), 0.0_dp)) * inv_dk &
                 + zup(j) + zdn(j)
          val = -diag_v * g(j, l, i)
          if (i > 1)  val = val + (max(SB(j, l, i-1), 0.0_dp) * inv_dB) * g(j, l, i-1)
          if (i < nB) val = val + (max(-SB(j, l, i+1), 0.0_dp) * inv_dB) * g(j, l, i+1)
          if (l > 1)  val = val + (max(Sk(j, l-1, i), 0.0_dp) * inv_dk) * g(j, l-1, i)
          if (l < nk) val = val + (max(-Sk(j, l+1, i), 0.0_dp) * inv_dk) * g(j, l+1, i)
          if (j > 1)  val = val + zup(j-1) * g(j-1, l, i)
          if (j < nz) val = val + zdn(j+1) * g(j+1, l, i)
          Ag(j, l, i) = val
          if (abs(val) > r_inf) r_inf = abs(val)
        end do
      end do
    end do
    !$omp end parallel do

    r_l2 = dnrm2(Ntot, Ag, 1)
    deallocate(Ag)
  end subroutine adjoint_residual_3d


  ! Solve stationary Kolmogorov forward equation A^T g = 0 by implicit
  ! pseudo-transient stepping [(1/dt_g) I - A^T] g^{n+1} = g^n / dt_g
  ! using OpenMP 4-direction wavefront line Gauss-Seidel on A^T.
  subroutine solve_ergodic_3d(SB, Sk, zup, zdn, dB, dk, g, iters_out, r_inf, r_l2)
    real(dp), intent(in)  :: SB(:,:,:), Sk(:,:,:), zup(:), zdn(:), dB, dk
    real(dp), intent(out) :: g(:,:,:)
    integer,  intent(out) :: iters_out
    real(dp), intent(out) :: r_inf, r_l2

    real(dp), allocatable :: b(:,:,:), spB(:,:,:), smB(:,:,:), spk(:,:,:), smk(:,:,:)
    real(dp), allocatable :: dg(:), rhs(:), cp(:), sub_z(:), sup_z(:)
    integer  :: nz, nk, nB, it, sw, s, i, l, j, i_lo, i_hi, inner
    real(dp) :: inv_dB, inv_dk, dt_g, inv_dt, r_val, den, gsum

    nz = size(g, 1); nk = size(g, 2); nB = size(g, 3)
    inv_dB = 1.0_dp / dB
    inv_dk = 1.0_dp / dk

    allocate(b(nz, nk, nB), spB(nz, nk, nB), smB(nz, nk, nB), spk(nz, nk, nB), smk(nz, nk, nB))
    allocate(sub_z(nz), sup_z(nz))

    ! Transpose of z-tridiagonal:
    ! In A^T, (j, j-1) has weight zup(j-1), and (j, j+1) has weight zdn(j+1)
    sub_z = 0.0_dp; sup_z = 0.0_dp
    do j = 2, nz
      sub_z(j) = zup(j-1)
    end do
    do j = 1, nz - 1
      sup_z(j) = zdn(j+1)
    end do

    !$omp parallel do collapse(2) schedule(static) private(i,l,j)
    do i = 1, nB
      do l = 1, nk
        do j = 1, nz
          spB(j, l, i) = max(SB(j, l, i), 0.0_dp) * inv_dB
          smB(j, l, i) = max(-SB(j, l, i), 0.0_dp) * inv_dB
          spk(j, l, i) = max(Sk(j, l, i), 0.0_dp) * inv_dk
          smk(j, l, i) = max(-Sk(j, l, i), 0.0_dp) * inv_dk
          g(j, l, i)   = 1.0_dp / real(nz * nk * nB, dp)
        end do
      end do
    end do
    !$omp end parallel do

    dt_g = 0.5_dp
    iters_out = 0
    r_inf = 1.0e30_dp
    r_l2  = 1.0e30_dp

    do it = 1, 400
      iters_out = it
      inv_dt = 1.0_dp / dt_g

      !$omp parallel do collapse(2) schedule(static) private(i,l,j)
      do i = 1, nB
        do l = 1, nk
          do j = 1, nz
            b(j, l, i) = inv_dt * g(j, l, i)
          end do
        end do
      end do
      !$omp end parallel do

      ! 4 inner 4-direction wavefront passes for [(1/dt_g)I - A^T] g_new = g_old / dt_g
      !$omp parallel private(dg, rhs, cp, inner, sw, s, i, l, j, i_lo, i_hi, r_val, den)
      allocate(dg(nz), rhs(nz), cp(nz))
      do inner = 1, 3
        ! Sweep 1: (+B, +k)
        do s = 2, nB + nk
          i_lo = max(1, s - nk); i_hi = min(nB, s - 1)
          !$omp do schedule(static)
          do i = i_lo, i_hi
            l = s - i
            do j = 1, nz
              dg(j) = inv_dt + spB(j,l,i) + smB(j,l,i) + spk(j,l,i) + smk(j,l,i) + zup(j) + zdn(j)
              r_val = b(j, l, i)
              if (i > 1)  r_val = r_val + spB(j, l, i-1) * g(j, l, i-1)
              if (i < nB) r_val = r_val + smB(j, l, i+1) * g(j, l, i+1)
              if (l > 1)  r_val = r_val + spk(j, l-1, i) * g(j, l-1, i)
              if (l < nk) r_val = r_val + smk(j, l+1, i) * g(j, l+1, i)
              rhs(j) = r_val
            end do
            cp(1)  = -sup_z(1) / dg(1)
            rhs(1) = rhs(1) / dg(1)
            do j = 2, nz
              den    = dg(j) + sub_z(j) * cp(j-1)
              cp(j)  = -sup_z(j) / den
              rhs(j) = (rhs(j) + sub_z(j) * rhs(j-1)) / den
            end do
            g(nz, l, i) = max(0.0_dp, rhs(nz))
            do j = nz - 1, 1, -1
              g(j, l, i) = max(0.0_dp, rhs(j) - cp(j) * g(j+1, l, i))
            end do
          end do
          !$omp end do
        end do

        ! Sweep 2: (-B, -k)
        do s = nB + nk, 2, -1
          i_lo = max(1, s - nk); i_hi = min(nB, s - 1)
          !$omp do schedule(static)
          do i = i_lo, i_hi
            l = s - i
            do j = 1, nz
              dg(j) = inv_dt + spB(j,l,i) + smB(j,l,i) + spk(j,l,i) + smk(j,l,i) + zup(j) + zdn(j)
              r_val = b(j, l, i)
              if (i > 1)  r_val = r_val + spB(j, l, i-1) * g(j, l, i-1)
              if (i < nB) r_val = r_val + smB(j, l, i+1) * g(j, l, i+1)
              if (l > 1)  r_val = r_val + spk(j, l-1, i) * g(j, l-1, i)
              if (l < nk) r_val = r_val + smk(j, l+1, i) * g(j, l+1, i)
              rhs(j) = r_val
            end do
            cp(1)  = -sup_z(1) / dg(1)
            rhs(1) = rhs(1) / dg(1)
            do j = 2, nz
              den    = dg(j) + sub_z(j) * cp(j-1)
              cp(j)  = -sup_z(j) / den
              rhs(j) = (rhs(j) + sub_z(j) * rhs(j-1)) / den
            end do
            g(nz, l, i) = max(0.0_dp, rhs(nz))
            do j = nz - 1, 1, -1
              g(j, l, i) = max(0.0_dp, rhs(j) - cp(j) * g(j+1, l, i))
            end do
          end do
          !$omp end do
        end do

        ! Sweep 3: (+B, -k)
        do s = 2, nB + nk
          i_lo = max(1, s - nk); i_hi = min(nB, s - 1)
          !$omp do schedule(static)
          do i = i_lo, i_hi
            l = nk + 1 - (s - i)
            do j = 1, nz
              dg(j) = inv_dt + spB(j,l,i) + smB(j,l,i) + spk(j,l,i) + smk(j,l,i) + zup(j) + zdn(j)
              r_val = b(j, l, i)
              if (i > 1)  r_val = r_val + spB(j, l, i-1) * g(j, l, i-1)
              if (i < nB) r_val = r_val + smB(j, l, i+1) * g(j, l, i+1)
              if (l > 1)  r_val = r_val + spk(j, l-1, i) * g(j, l-1, i)
              if (l < nk) r_val = r_val + smk(j, l+1, i) * g(j, l+1, i)
              rhs(j) = r_val
            end do
            cp(1)  = -sup_z(1) / dg(1)
            rhs(1) = rhs(1) / dg(1)
            do j = 2, nz
              den    = dg(j) + sub_z(j) * cp(j-1)
              cp(j)  = -sup_z(j) / den
              rhs(j) = (rhs(j) + sub_z(j) * rhs(j-1)) / den
            end do
            g(nz, l, i) = max(0.0_dp, rhs(nz))
            do j = nz - 1, 1, -1
              g(j, l, i) = max(0.0_dp, rhs(j) - cp(j) * g(j+1, l, i))
            end do
          end do
          !$omp end do
        end do

        ! Sweep 4: (-B, +k)
        do s = nB + nk, 2, -1
          i_lo = max(1, s - nk); i_hi = min(nB, s - 1)
          !$omp do schedule(static)
          do i = i_lo, i_hi
            l = nk + 1 - (s - i)
            do j = 1, nz
              dg(j) = inv_dt + spB(j,l,i) + smB(j,l,i) + spk(j,l,i) + smk(j,l,i) + zup(j) + zdn(j)
              r_val = b(j, l, i)
              if (i > 1)  r_val = r_val + spB(j, l, i-1) * g(j, l, i-1)
              if (i < nB) r_val = r_val + smB(j, l, i+1) * g(j, l, i+1)
              if (l > 1)  r_val = r_val + spk(j, l-1, i) * g(j, l-1, i)
              if (l < nk) r_val = r_val + smk(j, l+1, i) * g(j, l+1, i)
              rhs(j) = r_val
            end do
            cp(1)  = -sup_z(1) / dg(1)
            rhs(1) = rhs(1) / dg(1)
            do j = 2, nz
              den    = dg(j) + sub_z(j) * cp(j-1)
              cp(j)  = -sup_z(j) / den
              rhs(j) = (rhs(j) + sub_z(j) * rhs(j-1)) / den
            end do
            g(nz, l, i) = max(0.0_dp, rhs(nz))
            do j = nz - 1, 1, -1
              g(j, l, i) = max(0.0_dp, rhs(j) - cp(j) * g(j+1, l, i))
            end do
          end do
          !$omp end do
        end do
      end do
      deallocate(dg, rhs, cp)
      !$omp end parallel

      gsum = sum(g)
      g = g / max(gsum, 1.0e-300_dp)

      if (mod(it, 5) == 0 .or. it >= 30) then
        call adjoint_residual_3d(g, SB, Sk, zup, zdn, dB, dk, r_inf, r_l2)
        if (r_inf < 1.0e-11_dp .and. r_l2 < 1.0e-10_dp) exit
      end if

      dt_g = min(dt_g * 1.15_dp, 1.0e4_dp)
    end do

    call adjoint_residual_3d(g, SB, Sk, zup, zdn, dB, dk, r_inf, r_l2)
    deallocate(b, spB, smB, spk, smk, sub_z, sup_z)
  end subroutine solve_ergodic_3d

end module pd_linear_mod


module pd_sim_mod
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use mkl_vsl_type
  use mkl_vsl
  use pd_params_mod
  implicit none

  type :: MomentsPack
    ! Ergodic (instantaneous) moments
    real(dp) :: e_B_mean = 0.0_dp, e_k_mean = 0.0_dp, e_Y_mean = 0.0_dp
    real(dp) :: e_c_mean = 0.0_dp, e_I_mean = 0.0_dp, e_IY_mean = 0.0_dp, e_IY_sd = 0.0_dp, e_kY_mean = 0.0_dp
    real(dp) :: e_debt_y_mean = 0.0_dp, e_debt_y_sd = 0.0_dp
    real(dp) :: e_ds_y_mean = 0.0_dp, e_ds_y_sd = 0.0_dp, e_dd_y_mean = 0.0_dp
    real(dp) :: e_spread_mean = 0.0_dp, e_spread_sd = 0.0_dp
    real(dp) :: e_pd_point_freq = 0.0_dp, e_d_mean_cond = 0.0_dp, e_dc_y_mean_cond = 0.0_dp
    real(dp) :: e_c_sd_rel = 0.0_dp, e_corr_spread_y = 0.0_dp, e_corr_spread_debt = 0.0_dp
    real(dp) :: e_mass_B_top2 = 0.0_dp, e_mass_B_top10 = 0.0_dp
    real(dp) :: e_mass_k_lo2 = 0.0_dp, e_mass_k_hi2 = 0.0_dp
    real(dp) :: e_mass_full_def = 0.0_dp, e_mass_fd_issuing = 0.0_dp
    real(dp) :: e_mass_std_binds = 0.0_dp, e_max_B_mass = 0.0_dp
    real(dp) :: e_min_k_mass = 0.0_dp, e_max_k_mass = 0.0_dp

    ! Simulated annual-accounting moments (mean and across-path sd)
    real(dp) :: s_pd_freq = 0.0_dp, s_pd_freq_sd = 0.0_dp
    real(dp) :: s_pd_mean_cond = 0.0_dp, s_pd_mean_cond_sd = 0.0_dp
    real(dp) :: s_pd_sd_cond = 0.0_dp, s_pd_sd_cond_sd = 0.0_dp
    real(dp) :: s_debt_y_mean = 0.0_dp, s_debt_y_sd = 0.0_dp
    real(dp) :: s_ds_y_mean = 0.0_dp, s_ds_y_sd = 0.0_dp
    real(dp) :: s_dd_y_mean = 0.0_dp
    real(dp) :: s_spread_mean = 0.0_dp, s_spread_sd = 0.0_dp
    real(dp) :: s_y_persist = 0.0_dp, s_y_sd = 0.0_dp
    real(dp) :: s_c_sd_rel = 0.0_dp, s_dc_y_mean_cond = 0.0_dp, s_dc_y_sd_cond = 0.0_dp
    real(dp) :: s_corr_spread_y = 0.0_dp, s_corr_spread_debt = 0.0_dp
    real(dp) :: s_k_mean = 0.0_dp, s_k_y_mean = 0.0_dp, s_i_y_mean = 0.0_dp, s_i_y_sd = 0.0_dp
    real(dp) :: s_i_sd_rel = 0.0_dp, s_log_i_sd_rel = 0.0_dp, s_corr_i_y = 0.0_dp, s_corr_i_spread = 0.0_dp
    real(dp) :: s_corr_k_B = 0.0_dp, s_corr_k_spread = 0.0_dp
    real(dp) :: s_y_mean = 0.0_dp, s_y_pot_mean = 0.0_dp
  end type MomentsPack

contains

  pure real(dp) function interp3(F, nz, nk, nB, z0, inv_dz, k0, inv_dk, B0, inv_dB, z, kv, B)
    integer,  intent(in) :: nz, nk, nB
    real(dp), intent(in) :: F(nz, nk, nB), z0, inv_dz, k0, inv_dk, B0, inv_dB, z, kv, B

    integer  :: j, l, i
    real(dp) :: fz, fk, fB, wz, wk, wB
    real(dp) :: c00, c10, c01, c11, c0, c1

    fz = (z - z0) * inv_dz
    j  = max(1, min(nz - 1, int(floor(fz)) + 1))
    wz = min(1.0_dp, max(0.0_dp, fz - real(j - 1, dp)))

    fk = (kv - k0) * inv_dk
    l  = max(1, min(nk - 1, int(floor(fk)) + 1))
    wk = min(1.0_dp, max(0.0_dp, fk - real(l - 1, dp)))

    fB = (B - B0) * inv_dB
    i  = max(1, min(nB - 1, int(floor(fB)) + 1))
    wB = min(1.0_dp, max(0.0_dp, fB - real(i - 1, dp)))

    c00 = (1.0_dp - wz) * F(j, l,   i)   + wz * F(j+1, l,   i)
    c10 = (1.0_dp - wz) * F(j, l+1, i)   + wz * F(j+1, l+1, i)
    c01 = (1.0_dp - wz) * F(j, l,   i+1) + wz * F(j+1, l,   i+1)
    c11 = (1.0_dp - wz) * F(j, l+1, i+1) + wz * F(j+1, l+1, i+1)

    c0 = (1.0_dp - wk) * c00 + wk * c10
    c1 = (1.0_dp - wk) * c01 + wk * c11
    interp3 = (1.0_dp - wB) * c0 + wB * c1
  end function interp3

  ! The field at the nearest node: for the default intensity, which jumps at the default threshold, where
  ! interpolation would mix the two sides (the same rule as nearest() in code/episodes.py).
  pure real(dp) function nearest3(F, nz, nk, nB, z0, inv_dz, k0, inv_dk, B0, inv_dB, z, kv, B)
    integer,  intent(in) :: nz, nk, nB
    real(dp), intent(in) :: F(nz, nk, nB), z0, inv_dz, k0, inv_dk, B0, inv_dB, z, kv, B
    integer :: j, l, i
    j = max(1, min(nz, nint((z  - z0) * inv_dz) + 1))
    l = max(1, min(nk, nint((kv - k0) * inv_dk) + 1))
    i = max(1, min(nB, nint((B  - B0) * inv_dB) + 1))
    nearest3 = F(j, l, i)
  end function nearest3


  subroutine compute_ergodic_moments(p, Bg, kg, zg, ypot, Ffix, SB, Sk, c, d, q, g, M)
    type(ModelParams), intent(in)    :: p
    real(dp),          intent(in)    :: Bg(:), kg(:), zg(:), ypot(:,:), Ffix(:,:)
    real(dp),          intent(in)    :: SB(:,:,:), Sk(:,:,:), c(:,:,:), d(:,:,:), q(:,:,:), g(:,:,:)
    type(MomentsPack), intent(inout) :: M

    integer  :: nz, nk, nB, i, l, j
    real(dp) :: w, coupon, ynet, inv_v, debt_y, dd_y, ds_y, dc_y, sp, ly, lc
    real(dp) :: m_ly, m_lc, v_ly, v_lc, v_dy, v_ds, v_sp, v_iy, cov_sy, cov_sd, w_pd, ad, Lq
    real(dp) :: B_top10
    logical  :: capped

    nz = size(g, 1); nk = size(g, 2); nB = size(g, 3)
    coupon = p%delta + p%lam
    B_top10 = Bg(nB) - 0.10_dp * (Bg(nB) - Bg(1))

    ! Pass 1: means & diagnostic masses
    M%e_B_mean = 0.0_dp; M%e_k_mean = 0.0_dp; M%e_Y_mean = 0.0_dp
    M%e_c_mean = 0.0_dp; M%e_I_mean = 0.0_dp; M%e_IY_mean = 0.0_dp; M%e_kY_mean = 0.0_dp
    M%e_debt_y_mean = 0.0_dp; M%e_ds_y_mean = 0.0_dp; M%e_dd_y_mean = 0.0_dp
    M%e_spread_mean = 0.0_dp; M%e_pd_point_freq = 0.0_dp
    M%e_d_mean_cond = 0.0_dp; M%e_dc_y_mean_cond = 0.0_dp
    M%e_mass_B_top2 = 0.0_dp; M%e_mass_B_top10 = 0.0_dp
    M%e_mass_k_lo2 = 0.0_dp; M%e_mass_k_hi2 = 0.0_dp
    M%e_mass_full_def = 0.0_dp; M%e_mass_fd_issuing = 0.0_dp; M%e_mass_std_binds = 0.0_dp
    M%e_max_B_mass = Bg(1); M%e_min_k_mass = kg(nk); M%e_max_k_mass = kg(1)
    m_ly = 0.0_dp; m_lc = 0.0_dp; w_pd = 0.0_dp

    do i = 1, nB
      do l = 1, nk
        do j = 1, nz
          w = g(j, l, i)
          if (w <= 0.0_dp) cycle
          ynet   = phi_fn(d(j,l,i), Ffix(j, l), p%g0, p%g1) * ypot(j, l)
          inv_v  = Sk(j, l, i) + p%delta_k * kg(l)
          debt_y = Bg(i) / ynet
          dd_y   = coupon * Bg(i) / ynet
          ds_y   = (1.0_dp - d(j,l,i)) * dd_y
          dc_y   = d(j,l,i) * dd_y
          sp     = coupon / q(j,l,i) - (p%delta + p%r)

          M%e_B_mean      = M%e_B_mean      + w * Bg(i)
          M%e_k_mean      = M%e_k_mean      + w * kg(l)
          M%e_Y_mean      = M%e_Y_mean      + w * ynet
          M%e_c_mean      = M%e_c_mean      + w * c(j, l, i)
          M%e_I_mean      = M%e_I_mean      + w * inv_v
          M%e_IY_mean     = M%e_IY_mean     + w * (inv_v / ynet)
          M%e_kY_mean     = M%e_kY_mean     + w * (kg(l) / ynet)
          M%e_debt_y_mean = M%e_debt_y_mean + w * debt_y
          M%e_ds_y_mean   = M%e_ds_y_mean   + w * ds_y
          M%e_dd_y_mean   = M%e_dd_y_mean   + w * dd_y
          M%e_spread_mean = M%e_spread_mean + w * sp
          m_ly = m_ly + w * log(ynet)
          m_lc = m_lc + w * log(c(j, l, i))

          if (d(j, l, i) > 1.0e-10_dp) then
            w_pd = w_pd + w
            M%e_d_mean_cond    = M%e_d_mean_cond    + w * d(j, l, i)
            M%e_dc_y_mean_cond = M%e_dc_y_mean_cond + w * dc_y
          end if
          if (d(j, l, i) > 0.999_dp) then
            M%e_mass_full_def = M%e_mass_full_def + w
            if (SB(j, l, i) > 1.0e-10_dp) M%e_mass_fd_issuing = M%e_mass_fd_issuing + w
          end if
          if (i >= nB - 1) M%e_mass_B_top2  = M%e_mass_B_top2  + w
          if (Bg(i) > B_top10) M%e_mass_B_top10 = M%e_mass_B_top10 + w
          if (l <= 2)      M%e_mass_k_lo2   = M%e_mass_k_lo2   + w
          if (l >= nk - 1) M%e_mass_k_hi2   = M%e_mass_k_hi2   + w

          if (w > 1.0e-9_dp) then
            if (Bg(i) > M%e_max_B_mass) M%e_max_B_mass = Bg(i)
            if (kg(l) < M%e_min_k_mass) M%e_min_k_mass = kg(l)
            if (kg(l) > M%e_max_k_mass) M%e_max_k_mass = kg(l)
          end if

          call issue_cap(q(j,l,i), p%q_floor, p%q_band, p%l_band, capped, Lq)
          if (capped) then
            ad = (p%delta - p%kappa * coupon * d(j,l,i)) * Bg(i)
            if (SB(j,l,i) + ad >= Lq - 1.0e-6_dp) M%e_mass_std_binds = M%e_mass_std_binds + w
          end if
        end do
      end do
    end do

    M%e_pd_point_freq = w_pd
    if (w_pd > 1.0e-30_dp) then
      M%e_d_mean_cond    = M%e_d_mean_cond / w_pd
      M%e_dc_y_mean_cond = M%e_dc_y_mean_cond / w_pd
    end if

    ! Pass 2: variances and covariances
    v_ly = 0.0_dp; v_lc = 0.0_dp; v_dy = 0.0_dp; v_ds = 0.0_dp; v_sp = 0.0_dp; v_iy = 0.0_dp
    cov_sy = 0.0_dp; cov_sd = 0.0_dp
    do i = 1, nB
      do l = 1, nk
        do j = 1, nz
          w = g(j, l, i)
          if (w <= 0.0_dp) cycle
          ynet   = phi_fn(d(j,l,i), Ffix(j, l), p%g0, p%g1) * ypot(j, l)
          inv_v  = Sk(j, l, i) + p%delta_k * kg(l)
          debt_y = Bg(i) / ynet
          ds_y   = (1.0_dp - d(j,l,i)) * coupon * Bg(i) / ynet
          sp     = coupon / q(j,l,i) - (p%delta + p%r)
          ly     = log(ynet)
          lc     = log(c(j, l, i))

          v_ly   = v_ly   + w * (ly - m_ly)**2
          v_lc   = v_lc   + w * (lc - m_lc)**2
          v_dy   = v_dy   + w * (debt_y - M%e_debt_y_mean)**2
          v_ds   = v_ds   + w * (ds_y   - M%e_ds_y_mean)**2
          v_sp   = v_sp   + w * (sp     - M%e_spread_mean)**2
          v_iy   = v_iy   + w * (inv_v / ynet - M%e_IY_mean)**2
          cov_sy = cov_sy + w * (sp - M%e_spread_mean) * (ly - m_ly)
          cov_sd = cov_sd + w * (sp - M%e_spread_mean) * (debt_y - M%e_debt_y_mean)
        end do
      end do
    end do

    M%e_debt_y_sd = sqrt(max(0.0_dp, v_dy))
    M%e_ds_y_sd   = sqrt(max(0.0_dp, v_ds))
    M%e_spread_sd = sqrt(max(0.0_dp, v_sp))
    M%e_IY_sd     = sqrt(max(0.0_dp, v_iy))
    M%e_c_sd_rel  = sqrt(max(0.0_dp, v_lc)) / max(sqrt(max(0.0_dp, v_ly)), 1.0e-30_dp)
    M%e_corr_spread_y    = cov_sy / max(M%e_spread_sd * sqrt(max(0.0_dp, v_ly)), 1.0e-30_dp)
    M%e_corr_spread_debt = cov_sd / max(M%e_spread_sd * M%e_debt_y_sd, 1.0e-30_dp)
  end subroutine compute_ergodic_moments


  subroutine detrend_linear(x, n, xd)
    integer,  intent(in)  :: n
    real(dp), intent(in)  :: x(n)
    real(dp), intent(out) :: xd(n)
    real(dp) :: t_mean, x_mean, s_tt, s_tx, slope, intercept, ti
    integer  :: t
    t_mean = 0.5_dp * real(n + 1, dp)
    x_mean = sum(x) / real(n, dp)
    s_tt = 0.0_dp; s_tx = 0.0_dp
    do t = 1, n
      ti = real(t, dp) - t_mean
      s_tt = s_tt + ti * ti
      s_tx = s_tx + ti * (x(t) - x_mean)
    end do
    slope = s_tx / s_tt
    intercept = x_mean - slope * t_mean
    do t = 1, n
      xd(t) = x(t) - (intercept + slope * real(t, dp))
    end do
  end subroutine detrend_linear


  pure real(dp) function vec_corr(x, y, n)
    integer,  intent(in) :: n
    real(dp), intent(in) :: x(n), y(n)
    real(dp) :: mx, my, vx, vy, cxy
    mx  = sum(x) / real(n, dp)
    my  = sum(y) / real(n, dp)
    vx  = sum((x - mx)**2)
    vy  = sum((y - my)**2)
    cxy = sum((x - mx) * (y - my))
    vec_corr = cxy / max(sqrt(vx * vy), 1.0e-30_dp)
  end function vec_corr


  subroutine simulate_mc_3d(p, Bg, kg, zg, SB, Sk, c, d, q, M)
    type(ModelParams), intent(in)    :: p
    real(dp),          intent(in)    :: Bg(:), kg(:), zg(:)
    real(dp),          intent(in)    :: SB(:,:,:), Sk(:,:,:), c(:,:,:), d(:,:,:), q(:,:,:)
    type(MomentsPack), intent(inout) :: M

    integer, parameter :: NMOM = 29
    integer  :: nz, nk, nB, nP, Ttot, Tkeep, nstep, path, t, step, idx, errcode, n_inpd
    real(dp) :: dt, sqrt_dt, inv_dz, inv_dk, inv_dB, zmin, zmax, kmin, kmax, Bmin, Bmax, coupon
    real(dp) :: B, kv, z, Sv, Skv, dv, cv, qv, ypot, ynet, Ff, due, inv_v
    real(dp) :: y_acc, yp_acc, c_acc, i_acc, dd_acc, ds_acc, dc_acc
    real(dp) :: pm(NMOM, p%n_paths), means(NMOM), sds(NMOM)

    real(dp), allocatable :: zrand(:)
    real(dp), allocatable :: y_arr(:), yp_arr(:), c_arr(:), i_arr(:), pd_arr(:), iy_arr(:)
    real(dp), allocatable :: B_arr(:), k_arr(:), sp_arr(:), dy_arr(:), dsy_arr(:), ddy_arr(:), dcy_arr(:)
    real(dp), allocatable :: ly(:), lc(:), li(:), ly_d(:), lc_d(:), li_d(:)
    real(dp) :: m_pd, m_dcy, v_pd, v_dcy, sd_y, sd_c, sd_i, sd_li, m_i, m_y, m_iy
    type(VSL_STREAM_STATE) :: stream

    nz = size(zg); nk = size(kg); nB = size(Bg)
    nP = p%n_paths
    Tkeep = p%T_years
    Ttot  = Tkeep + p%burn_years
    nstep = p%steps_per_year
    dt      = 1.0_dp / real(nstep, dp)
    sqrt_dt = sqrt(dt)
    zmin = zg(1); zmax = zg(nz); inv_dz = real(nz - 1, dp) / (zmax - zmin)
    kmin = kg(1); kmax = kg(nk); inv_dk = real(nk - 1, dp) / (kmax - kmin)
    Bmin = Bg(1); Bmax = Bg(nB); inv_dB = real(nB - 1, dp) / (Bmax - Bmin)
    coupon = p%delta + p%lam
    pm = 0.0_dp

    !$omp parallel do schedule(static) &
    !$omp private(path,stream,errcode,zrand,y_arr,yp_arr,c_arr,i_arr,pd_arr,iy_arr, &
    !$omp         B_arr,k_arr,sp_arr,dy_arr,dsy_arr,ddy_arr,dcy_arr,ly,lc,li,ly_d,lc_d,li_d, &
    !$omp         B,kv,z,t,step,idx,Sv,Skv,dv,cv,qv,ypot,ynet,Ff,due,inv_v, &
    !$omp         y_acc,yp_acc,c_acc,i_acc,dd_acc,ds_acc,dc_acc,n_inpd,m_pd,m_dcy,v_pd,v_dcy, &
    !$omp         sd_y,sd_c,sd_i,sd_li,m_i,m_y,m_iy)
    do path = 1, nP
      allocate(zrand(nstep))
      allocate(y_arr(Tkeep), yp_arr(Tkeep), c_arr(Tkeep), i_arr(Tkeep), pd_arr(Tkeep), iy_arr(Tkeep))
      allocate(B_arr(Tkeep), k_arr(Tkeep), sp_arr(Tkeep), dy_arr(Tkeep), dsy_arr(Tkeep), ddy_arr(Tkeep), dcy_arr(Tkeep))
      allocate(ly(Tkeep), lc(Tkeep), li(Tkeep), ly_d(Tkeep), lc_d(Tkeep), li_d(Tkeep))

      errcode = vslnewstream(stream, VSL_BRNG_PHILOX4X32X10, p%seed + 1000 * (path - 1))

      B  = 0.25_dp * (Bmin + Bmax)
      kv = p%k_star
      z  = 0.0_dp

      do t = 1, Ttot
        errcode = vdrnggaussian(VSL_RNG_METHOD_GAUSSIAN_ICDF, stream, nstep, zrand, 0.0_dp, 1.0_dp)
        y_acc = 0.0_dp; yp_acc = 0.0_dp; c_acc = 0.0_dp; i_acc = 0.0_dp
        dd_acc = 0.0_dp; ds_acc = 0.0_dp; dc_acc = 0.0_dp

        do step = 1, nstep
          Sv  = interp3(SB, nz, nk, nB, zmin, inv_dz, kmin, inv_dk, Bmin, inv_dB, z, kv, B)
          Skv = interp3(Sk, nz, nk, nB, zmin, inv_dz, kmin, inv_dk, Bmin, inv_dB, z, kv, B)
          dv  = nearest3(d, nz, nk, nB, zmin, inv_dz, kmin, inv_dk, Bmin, inv_dB, z, kv, B)
          cv  = interp3(c,  nz, nk, nB, zmin, inv_dz, kmin, inv_dk, Bmin, inv_dB, z, kv, B)
          dv  = min(1.0_dp, max(0.0_dp, dv))

          ypot  = p%A_prod * exp(z) * (kv ** p%alpha)
          Ff    = F_fix_level(z, p%g2, p%ztilde, p%F_min)
          ynet  = phi_fn(dv, Ff, p%g0, p%g1) * ypot
          inv_v = Skv + p%delta_k * kv
          due   = coupon * B

          y_acc  = y_acc  + ynet  * dt
          yp_acc = yp_acc + ypot  * dt
          c_acc  = c_acc  + cv    * dt
          i_acc  = i_acc  + inv_v * dt
          dd_acc = dd_acc + due   * dt
          ds_acc = ds_acc + (1.0_dp - dv) * due * dt
          dc_acc = dc_acc + dv * due * dt

          B  = min(Bmax, max(Bmin, B  + Sv  * dt))
          kv = min(kmax, max(kmin, kv + Skv * dt))
          z  = z - p%mu * z * dt + p%sigma * sqrt_dt * zrand(step)
          if (z < zmin) z = 2.0_dp * zmin - z
          if (z > zmax) z = 2.0_dp * zmax - z
          z = min(zmax, max(zmin, z))
        end do

        if (t > p%burn_years) then
          idx = t - p%burn_years
          qv  = interp3(q, nz, nk, nB, zmin, inv_dz, kmin, inv_dk, Bmin, inv_dB, z, kv, B)
          y_arr(idx)   = y_acc
          yp_arr(idx)  = yp_acc
          c_arr(idx)   = c_acc
          i_arr(idx)   = i_acc
          B_arr(idx)   = B
          k_arr(idx)   = kv
          sp_arr(idx)  = coupon / max(qv, 1.0e-12_dp) - (p%delta + p%r)
          if (dd_acc > 1.0e-12_dp) then
            pd_arr(idx) = dc_acc / dd_acc
          else
            pd_arr(idx) = 0.0_dp
          end if
          dy_arr(idx)  = B / y_acc
          dsy_arr(idx) = ds_acc / y_acc
          ddy_arr(idx) = dd_acc / y_acc
          dcy_arr(idx) = dc_acc / y_acc
        end if
      end do

      errcode = vsldeletestream(stream)

      ! Compute path moments
      ly = log(y_arr); lc = log(c_arr)
      call detrend_linear(ly, Tkeep, ly_d)
      call detrend_linear(lc, Tkeep, lc_d)

      n_inpd = 0; m_pd = 0.0_dp; m_dcy = 0.0_dp
      do idx = 1, Tkeep
        if (pd_arr(idx) > 0.0_dp) then
          n_inpd = n_inpd + 1
          m_pd   = m_pd  + pd_arr(idx)
          m_dcy  = m_dcy + dcy_arr(idx)
        end if
      end do
      if (n_inpd > 0) then
        m_pd  = m_pd  / real(n_inpd, dp)
        m_dcy = m_dcy / real(n_inpd, dp)
      end if
      v_pd = 0.0_dp; v_dcy = 0.0_dp
      do idx = 1, Tkeep
        if (pd_arr(idx) > 0.0_dp) then
          v_pd  = v_pd  + (pd_arr(idx)  - m_pd)**2
          v_dcy = v_dcy + (dcy_arr(idx) - m_dcy)**2
        end if
      end do
      if (n_inpd > 0) then
        v_pd  = sqrt(v_pd  / real(n_inpd, dp))
        v_dcy = sqrt(v_dcy / real(n_inpd, dp))
      end if

      sd_y = sqrt(sum(ly_d**2) / real(Tkeep, dp))
      sd_c = sqrt(sum(lc_d**2) / real(Tkeep, dp))
      m_y  = sum(y_arr) / real(Tkeep, dp)
      m_i  = sum(i_arr) / real(Tkeep, dp)
      sd_i = sqrt(sum((i_arr - m_i)**2) / real(Tkeep, dp))
      iy_arr = i_arr / y_arr
      m_iy   = sum(iy_arr) / real(Tkeep, dp)
      if (minval(i_arr) > 1.0e-10_dp) then
        li = log(i_arr)
        call detrend_linear(li, Tkeep, li_d)
        sd_li = sqrt(sum(li_d**2) / real(Tkeep, dp))
      else
        sd_li = sd_i / max(abs(m_i), 1.0e-30_dp)
      end if

      pm(1,  path) = real(n_inpd, dp) / real(Tkeep, dp)
      pm(2,  path) = m_pd
      pm(3,  path) = v_pd
      pm(4,  path) = sum(dy_arr) / real(Tkeep, dp)
      pm(5,  path) = sqrt(sum((dy_arr - pm(4, path))**2) / real(Tkeep, dp))
      pm(6,  path) = sum(dsy_arr) / real(Tkeep, dp)
      pm(7,  path) = sqrt(sum((dsy_arr - pm(6, path))**2) / real(Tkeep, dp))
      pm(8,  path) = sum(ddy_arr) / real(Tkeep, dp)
      pm(9,  path) = sum(sp_arr) / real(Tkeep, dp)
      pm(10, path) = sqrt(sum((sp_arr - pm(9, path))**2) / real(Tkeep, dp))
      pm(11, path) = vec_corr(ly_d(2:Tkeep), ly_d(1:Tkeep-1), Tkeep - 1)
      pm(12, path) = sd_y
      pm(13, path) = sd_c / max(sd_y, 1.0e-30_dp)
      pm(14, path) = m_dcy
      pm(15, path) = v_dcy
      pm(16, path) = vec_corr(sp_arr, ly_d, Tkeep)
      pm(17, path) = vec_corr(sp_arr, dy_arr, Tkeep)
      pm(18, path) = sum(k_arr) / real(Tkeep, dp)
      pm(19, path) = sum(k_arr / y_arr) / real(Tkeep, dp)
      pm(20, path) = m_iy
      pm(21, path) = (sd_i / max(abs(m_i), 1.0e-30_dp)) / max(sd_y, 1.0e-30_dp)
      pm(22, path) = vec_corr(i_arr, ly_d, Tkeep)
      pm(23, path) = vec_corr(i_arr, sp_arr, Tkeep)
      pm(24, path) = vec_corr(k_arr, B_arr, Tkeep)
      pm(25, path) = vec_corr(k_arr, sp_arr, Tkeep)
      pm(26, path) = m_y
      pm(27, path) = sum(yp_arr) / real(Tkeep, dp)
      pm(28, path) = sqrt(sum((iy_arr - m_iy)**2) / real(Tkeep, dp))
      pm(29, path) = sd_li / max(sd_y, 1.0e-30_dp)

      deallocate(zrand, y_arr, yp_arr, c_arr, i_arr, pd_arr, iy_arr, B_arr, k_arr, sp_arr)
      deallocate(dy_arr, dsy_arr, ddy_arr, dcy_arr, ly, lc, li, ly_d, lc_d, li_d)
    end do
    !$omp end parallel do

    do idx = 1, NMOM
      means(idx) = sum(pm(idx, :)) / real(nP, dp)
      sds(idx)   = sqrt(sum((pm(idx, :) - means(idx))**2) / real(nP, dp))
    end do

    M%s_pd_freq         = means(1);  M%s_pd_freq_sd      = sds(1)
    M%s_pd_mean_cond    = means(2);  M%s_pd_mean_cond_sd = sds(2)
    M%s_pd_sd_cond      = means(3);  M%s_pd_sd_cond_sd   = sds(3)
    M%s_debt_y_mean     = means(4);  M%s_debt_y_sd       = means(5)
    M%s_ds_y_mean       = means(6);  M%s_ds_y_sd         = means(7)
    M%s_dd_y_mean       = means(8)
    M%s_spread_mean     = means(9);  M%s_spread_sd       = means(10)
    M%s_y_persist       = means(11); M%s_y_sd            = means(12)
    M%s_c_sd_rel        = means(13)
    M%s_dc_y_mean_cond  = means(14); M%s_dc_y_sd_cond    = means(15)
    M%s_corr_spread_y   = means(16); M%s_corr_spread_debt = means(17)
    M%s_k_mean          = means(18); M%s_k_y_mean        = means(19)
    M%s_i_y_mean        = means(20); M%s_i_sd_rel        = means(21)
    M%s_corr_i_y        = means(22); M%s_corr_i_spread   = means(23)
    M%s_corr_k_B        = means(24); M%s_corr_k_spread   = means(25)
    M%s_y_mean          = means(26); M%s_y_pot_mean      = means(27)
    M%s_i_y_sd          = means(28); M%s_log_i_sd_rel    = means(29)
  end subroutine simulate_mc_3d

end module pd_sim_mod


program partial_capital
  use, intrinsic :: iso_fortran_env, only: dp => real64, i1 => int8, i8 => int64
  use omp_lib
  use pd_params_mod
  use pd_policy_mod
  use pd_linear_mod
  use pd_sim_mod
  implicit none

  type(ModelParams) :: p
  type(MomentsPack) :: M

  real(dp), allocatable :: Bg(:), kg(:), zg(:), Ffix(:,:), zup(:), zdn(:), ypot(:,:)
  real(dp), allocatable :: V(:,:,:), q(:,:,:), SB(:,:,:), Sk(:,:,:), c(:,:,:), d(:,:,:), u(:,:,:)
  real(dp), allocatable :: inv_arr(:,:,:), g(:,:,:)

  integer  :: nB, nk, nz, i, l, j, it, erg_iters, total_passes
  integer  :: n_threads, u_bin, u_json, nBc, nkc, nzc, itc, passc
  real(dp) :: dB, dk, dz, zmin, zmax, diff_z, mz, coupon, rV, rq
  real(dp) :: erg_rinf, erg_rl2, c_guess, rVc, rqc, dt_tail_max
  real(dp) :: t0, t_coarse, t_solve, t_erg, t_mc, t_total
  logical  :: converged, convc, skip_mc
  character(len=512) :: cmd_mkdir, path_grids, path_sol, path_meta
  character(len=64)  :: os_env
  real(dp), allocatable :: Bgc(:), kgc(:), zgc(:), Vc(:,:,:), qc(:,:,:)

  skip_mc    = .false.
  call parse_cli(p, skip_mc)
  call finalize_params(p)

  nB = p%nB; nk = p%nk; nz = p%nz
  n_threads = omp_get_max_threads()
  coupon = p%delta + p%lam

  write(*,'(A)') '========================================================================'
  write(*,'(A)') ' Continuous-Time Sovereign Partial Default with Capital Accumulation'
  write(*,'(A)') ' Intel Fortran (ifx) + OpenMP + Intel MKL 3D Upwind Solver'
  write(*,'(A)') '========================================================================'
  write(*,'(A,I4,A,I4,A,I4,A,I9,A,I3,A)') ' Grid: (nB, nK, nz) = (', nB, ',', nk, ',', nz, &
       ')  N =', nB*nk*nz, '  OpenMP threads =', n_threads
  write(*,'(A,F6.3,A,F6.3,A,F6.3,A,F8.4,A,F7.4)') ' Capital: alpha=', p%alpha, ' delta_K=', p%delta_k, &
       ' chi=', p%chi, ' K*=', p%k_star, ' A=', p%A_prod
  write(*,'(A,F6.3,A,F6.3,A,F6.3,A,F6.3,A,F6.3)') ' Domain:  B in [', p%B_min, ',', p%B_max, &
       ']  K in [', p%k_min, ',', p%k_max, ']  q_floor=', p%q_floor
  write(*,'(A,A)') ' Output:  ', trim(p%out_dir)
  write(*,'(A)') '------------------------------------------------------------------------'

  ! Allocate arrays (z fastest, then k, then B)
  allocate(Bg(nB), kg(nk), zg(nz), Ffix(nz, nk), zup(nz), zdn(nz), ypot(nz, nk))
  allocate(V(nz,nk,nB), q(nz,nk,nB), SB(nz,nk,nB), Sk(nz,nk,nB))
  allocate(c(nz,nk,nB), d(nz,nk,nB), u(nz,nk,nB), inv_arr(nz,nk,nB), g(nz,nk,nB))

  ! Construct grids
  dB = (p%B_max - p%B_min) / real(nB - 1, dp)
  dk = (p%k_max - p%k_min) / real(nk - 1, dp)
  zmin = -p%n_sd * p%sd_z
  zmax =  p%n_sd * p%sd_z
  dz = (zmax - zmin) / real(nz - 1, dp)

  do i = 1, nB
    Bg(i) = p%B_min + real(i - 1, dp) * dB
  end do
  do l = 1, nk
    kg(l) = p%k_min + real(l - 1, dp) * dk
  end do
  do j = 1, nz
    zg(j)   = zmin + real(j - 1, dp) * dz
  end do

  ! OU generator coefficients in z (reflecting barriers)
  diff_z = 0.5_dp * p%sigma * p%sigma / (dz * dz)
  zup = 0.0_dp; zdn = 0.0_dp
  do j = 1, nz
    mz = -p%mu * zg(j)
    if (j < nz) zup(j) = max(mz,  0.0_dp) / dz + diff_z
    if (j > 1)  zdn(j) = max(-mz, 0.0_dp) / dz + diff_z
  end do

  ! Precompute full-repayment output y_pot(j, l)
  do l = 1, nk
    do j = 1, nz
      ypot(j, l) = p%A_prod * exp(zg(j)) * (kg(l) ** p%alpha)
      Ffix(j, l) = F_fix_level(zg(j), p%g2, p%ztilde, p%F_min)
    end do
  end do

  t0 = omp_get_wtime()
  t_coarse = 0.0_dp

  ! Stage 1: solve from the cold guess on a grid of about half the points, and interpolate to the full grid
  if (nB * nk * nz > 25000) then
    nBc = max(21, (nB + 1) / 2)
    nkc = max(15, (nk + 1) / 2)
    nzc = max(15, (nz + 1) / 2)
    allocate(Bgc(nBc), kgc(nkc), zgc(nzc), Vc(nzc, nkc, nBc), qc(nzc, nkc, nBc))
    write(*,'(A,I3,A,I3,A,I3,A)') ' Stage 1 (Coarse warm start): (', nBc, ',', nkc, ',', nzc, ')'
    call solve_pde_grid(p, nBc, nkc, nzc, Bgc, kgc, zgc, Vc, qc, &
                        .false., 1.0e-5_dp, 1.0e-5_dp, 1500, min(0.15_dp, 2.0_dp * p%dt_max), &
                        min(0.20_dp, 2.5_dp * p%dt_max), &
                        convc, itc, passc, rVc, rqc, .false.)
    t_coarse = omp_get_wtime() - t0
    write(*,'(A,I4,A,F6.2,A,ES9.2,A,ES9.2)') '   Coarse done in ', itc, ' steps (', t_coarse, &
      's)  resV=', rVc, ' resq=', rqc
    ! Prolongate (Vc, qc) -> (V, q) via trilinear interpolation
    !$omp parallel do collapse(2) schedule(static) private(i,l,j)
    do i = 1, nB
      do l = 1, nk
        do j = 1, nz
          V(j, l, i) = interp3(Vc, nzc, nkc, nBc, zgc(1), real(nzc-1,dp)/(zgc(nzc)-zgc(1)), &
                               kgc(1), real(nkc-1,dp)/(kgc(nkc)-kgc(1)), &
                               Bgc(1), real(nBc-1,dp)/(Bgc(nBc)-Bgc(1)), zg(j), kg(l), Bg(i))
          q(j, l, i) = min(1.0_dp, max(1.0e-12_dp, &
                       interp3(qc, nzc, nkc, nBc, zgc(1), real(nzc-1,dp)/(zgc(nzc)-zgc(1)), &
                               kgc(1), real(nkc-1,dp)/(kgc(nkc)-kgc(1)), &
                               Bgc(1), real(nBc-1,dp)/(Bgc(nBc)-Bgc(1)), zg(j), kg(l), Bg(i))))
        end do
      end do
    end do
    !$omp end parallel do
    deallocate(Bgc, kgc, zgc, Vc, qc)
    write(*,'(A)') ' Stage 2 (Fine grid polish):'
  else
    ! Cold initial guess: q = 1, V smooth & strictly increasing in K, decreasing in B
    !$omp parallel do collapse(2) schedule(static) private(i,l,j,c_guess)
    do i = 1, nB
      do l = 1, nk
        do j = 1, nz
          q(j, l, i) = 1.0_dp
          c_guess = max(p%cmin_frac * ypot(j, l), ypot(j, l) - p%delta_k * p%k_star - p%r * Bg(i))
          V(j, l, i) = u_fn(c_guess, p%nu) / p%rho
        end do
      end do
    end do
    !$omp end parallel do
  end if

  ! Stage 2: Full-grid PDE solve (strictly respect --dtmax)
  dt_tail_max = p%dt_max
  call solve_pde_grid(p, nB, nk, nz, Bg, kg, zg, V, q, &
                      .true., p%tolV, p%tolq, p%maxit, p%dt_max, dt_tail_max, &
                      converged, it, total_passes, rV, rq, .true., &
                      SB_out=SB, Sk_out=Sk, c_out=c, d_out=d, u_out=u)
  t_solve = omp_get_wtime() - t0

  do i = 1, nB
    do l = 1, nk
      do j = 1, nz
        inv_arr(j, l, i) = Sk(j, l, i) + p%delta_k * kg(l)
      end do
    end do
  end do

  write(*,'(A)') '------------------------------------------------------------------------'
  if (converged) then
    write(*,'(A,I5,A,F7.2,A,I7,A,ES9.2,A,ES9.2)') ' CONVERGED in ', it, ' steps (', t_solve, &
      's, ', total_passes, ' sweep passes)  resV=', rV, ' resq=', rq
  else
    write(*,'(A,I5,A,F7.2,A,ES9.2,A,ES9.2)') ' NOT converged after ', it, ' steps (', t_solve, &
      's)  resV=', rV, ' resq=', rq
  end if

  ! Compute 3D ergodic distribution A^T g = 0
  t_erg = omp_get_wtime()
  call solve_ergodic_3d(SB, Sk, zup, zdn, dB, dk, g, erg_iters, erg_rinf, erg_rl2)
  t_erg = omp_get_wtime() - t_erg
  write(*,'(A,I4,A,F6.2,A,ES9.2,A,ES9.2)') ' Ergodic density: ', erg_iters, ' steps (', t_erg, &
    's)  max|A^T g|=', erg_rinf, '  ||A^T g||_2=', erg_rl2

  call compute_ergodic_moments(p, Bg, kg, zg, ypot, Ffix, SB, Sk, c, d, q, g, M)

  ! Run parallel MKL VSL Monte Carlo simulation
  t_mc = 0.0_dp
  if (.not. skip_mc) then
    t_mc = omp_get_wtime()
    call simulate_mc_3d(p, Bg, kg, zg, SB, Sk, c, d, q, M)
    t_mc = omp_get_wtime() - t_mc
    write(*,'(A,I3,A,I6,A,F6.2,A)') ' Monte Carlo (MKL VSL): ', p%n_paths, ' paths x ', p%T_years, &
      ' yrs (', t_mc, 's)'
  end if
  t_total = omp_get_wtime() - t0

  ! Print concise summary table
  write(*,'(A)') '------------------------------------------------------------------------'
  write(*,'(A)') ' Boundary & Admissibility Diagnostics:'
  write(*,'(A,ES9.2,A,ES9.2,A,F6.3)') '   B top2 mass=', M%e_mass_B_top2, &
       '  B top10% mass=', M%e_mass_B_top10, '  max B w/ mass=', M%e_max_B_mass
  write(*,'(A,ES9.2,A,ES9.2,A,F6.3,A,F6.3,A)') '   K lo2 mass =', M%e_mass_k_lo2, &
       '  K hi2 mass   =', M%e_mass_k_hi2, '  K support=[', M%e_min_k_mass, ',', M%e_max_k_mass, ']'
  write(*,'(A,ES9.2,A,ES9.2,A,F7.4)') '   full def   =', M%e_mass_full_def, &
       '  fd issuing   =', M%e_mass_fd_issuing, '  std binds=', M%e_mass_std_binds
  write(*,'(A)') '------------------------------------------------------------------------'
  write(*,'(A)') ' Key Equilibrium Moments (Ergodic / Annual MC):'
  write(*,'(A,F7.4,A,F7.4,A,F7.4,A,F7.4)') '   E[Y]=', M%e_Y_mean, '  E[K]=', M%e_k_mean, &
       '  E[K/Y]=', M%e_kY_mean, '  E[I/Y]=', M%e_IY_mean
  write(*,'(A,F7.4,A,F7.4,A,F7.4,A,F7.4)') '   E[B/Y]=', M%e_debt_y_mean, '  sd(B/Y)=', M%e_debt_y_sd, &
       '  E[ds/Y]=', M%e_ds_y_mean, '  E[dd/Y]=', M%e_dd_y_mean
  write(*,'(A,F7.4,A,F7.4,A,F7.4,A,F7.4)') '   E[sp]=', M%e_spread_mean, '  sd(sp)=', M%e_spread_sd, &
       '  P(d>0) erg=', M%e_pd_point_freq, '  E[d|d>0]=', M%e_d_mean_cond
  if (.not. skip_mc) then
    write(*,'(A,F7.4,A,F7.4,A,F7.4,A,F7.4)') '   MC pd_freq=', M%s_pd_freq, '  pd_mean|pd=', M%s_pd_mean_cond, &
         '  sd(y)=', M%s_y_sd, '  rho(y)=', M%s_y_persist
    write(*,'(A,F7.4,A,F7.4,A,F7.4,A,F7.4)') '   MC c_sd/y=', M%s_c_sd_rel, '  I_sd/y=', M%s_log_i_sd_rel, &
         '  sd(I/Y)=', M%s_i_y_sd, '  corr(I,y)=', M%s_corr_i_y
    write(*,'(A,F7.4,A,F7.4,A,F7.4,A,F7.4)') '   MC corr(I,sp)=', M%s_corr_i_spread, &
         '  corr(sp,y)=', M%s_corr_spread_y, &
         '  corr(sp,B/Y)=', M%s_corr_spread_debt, '  corr(K,sp)=', M%s_corr_k_spread
  end if
  write(*,'(A,F7.2,A)') ' Total wall time: ', t_total, 's'
  write(*,'(A)') '========================================================================'

  ! Ensure output directory exists (cross-platform: Windows cmd mkdir vs POSIX mkdir -p)
  os_env = ''
  call get_environment_variable('OS', os_env)
  if (index(os_env, 'Windows') > 0) then
    cmd_mkdir = trim(p%out_dir)
    do i = 1, len_trim(cmd_mkdir)
      if (cmd_mkdir(i:i) == '/') cmd_mkdir(i:i) = '\'
    end do
    cmd_mkdir = 'cmd /c if not exist "' // trim(cmd_mkdir) // '" mkdir "' // trim(cmd_mkdir) // '"'
  else
    cmd_mkdir = 'mkdir -p "' // trim(p%out_dir) // '"'
  end if
  call execute_command_line(trim(cmd_mkdir))

  path_grids = trim(p%out_dir) // '/grids.bin'
  path_sol   = trim(p%out_dir) // '/solution.bin'
  path_meta  = trim(p%out_dir) // '/meta.json'

  open(newunit=u_bin, file=trim(path_grids), access='stream', form='unformatted', status='replace')
  write(u_bin) Bg, kg, zg
  close(u_bin)

  open(newunit=u_bin, file=trim(path_sol), access='stream', form='unformatted', status='replace')
  write(u_bin) V, q, SB, Sk, c, d, inv_arr, g
  close(u_bin)

  open(newunit=u_json, file=trim(path_meta), status='replace', action='write')
  call write_meta_json(u_json, p, M, converged, it, total_passes, rV, rq, &
                       erg_iters, erg_rinf, erg_rl2, t_solve, t_erg, t_mc, t_total, n_threads, skip_mc)
  close(u_json)

  write(*,'(A,A)') ' Saved outputs to ', trim(p%out_dir)

contains

  subroutine solve_pde_grid(p, nB, nk, nz, Bg, kg, zg, V, q, &
                            warm_in, tolV_loc, tolq_loc, maxit_loc, dt_base, dt_tail, &
                            conv_out, it_out, passes_out, rV_out, rq_out, verbose, &
                            SB_out, Sk_out, c_out, d_out, u_out)
    type(ModelParams), intent(in)    :: p
    integer,           intent(in)    :: nB, nk, nz, maxit_loc
    real(dp),          intent(inout) :: Bg(nB), kg(nk), zg(nz), V(nz,nk,nB), q(nz,nk,nB)
    logical,           intent(in)    :: warm_in, verbose
    real(dp),          intent(in)    :: tolV_loc, tolq_loc, dt_base, dt_tail
    logical,           intent(out)   :: conv_out
    integer,           intent(out)   :: it_out, passes_out
    real(dp),          intent(out)   :: rV_out, rq_out
    real(dp), intent(out), optional  :: SB_out(nz,nk,nB), Sk_out(nz,nk,nB), c_out(nz,nk,nB)
    real(dp), intent(out), optional  :: d_out(nz,nk,nB), u_out(nz,nk,nB)

    real(dp), allocatable :: Ffix(:,:), zup(:), zdn(:), ypot(:,:)
    real(dp), allocatable :: SB(:,:,:), Sk(:,:,:), c(:,:,:), d(:,:,:), u(:,:,:)
    real(dp), allocatable :: rhs_V(:,:,:), rhs_q(:,:,:), cc_q(:,:,:), q_prev(:,:,:)

    integer  :: i, l, j, it, p1, p2
    real(dp) :: dB, dk, dz, zmin, zmax, diff_z, mz, dt, dt_q, inv_dt, inv_dt_q
    real(dp) :: coupon, rV, rq, rq_prev, res1, res2, c_guess, t_start, dt_cap_now
    real(dp) :: met, win_best, prev_best, damp, damp_max, f_nat, relax_loc
    integer  :: n_damp

    allocate(Ffix(nz, nk), zup(nz), zdn(nz), ypot(nz, nk))
    allocate(SB(nz,nk,nB), Sk(nz,nk,nB), c(nz,nk,nB), d(nz,nk,nB), u(nz,nk,nB))
    allocate(rhs_V(nz,nk,nB), rhs_q(nz,nk,nB), cc_q(nz,nk,nB), q_prev(nz,nk,nB))

    dB = (p%B_max - p%B_min) / real(nB - 1, dp)
    dk = (p%k_max - p%k_min) / real(nk - 1, dp)
    zmin = -p%n_sd * p%sd_z; zmax = p%n_sd * p%sd_z
    dz = (zmax - zmin) / real(nz - 1, dp)
    coupon = p%delta + p%lam

    do i = 1, nB; Bg(i) = p%B_min + real(i - 1, dp) * dB; end do
    do l = 1, nk; kg(l) = p%k_min + real(l - 1, dp) * dk; end do
    do j = 1, nz
      zg(j)   = zmin + real(j - 1, dp) * dz
    end do

    diff_z = 0.5_dp * p%sigma * p%sigma / (dz * dz)
    zup = 0.0_dp; zdn = 0.0_dp
    do j = 1, nz
      mz = -p%mu * zg(j)
      if (j < nz) zup(j) = max(mz,  0.0_dp) / dz + diff_z
      if (j > 1)  zdn(j) = max(-mz, 0.0_dp) / dz + diff_z
    end do
    do l = 1, nk
      do j = 1, nz
        ypot(j, l) = p%A_prod * exp(zg(j)) * (kg(l) ** p%alpha)
        Ffix(j, l) = F_fix_level(zg(j), p%g2, p%ztilde, p%F_min)
      end do
    end do

    if (.not. warm_in) then
      !$omp parallel do collapse(2) schedule(static) private(i,l,j,c_guess)
      do i = 1, nB
        do l = 1, nk
          do j = 1, nz
            q(j, l, i) = 1.0_dp
            c_guess = max(p%cmin_frac * ypot(j, l), ypot(j, l) - p%delta_k * p%k_star - p%r * Bg(i))
            V(j, l, i) = u_fn(c_guess, p%nu) / p%rho
          end do
        end do
      end do
      !$omp end parallel do
    end if

    conv_out = .false.; passes_out = 0
    dt = p%dt0
    rV = 1.0e30_dp; rq = 1.0e30_dp; rq_prev = 1.0e30_dp
    win_best = huge(1.0_dp); prev_best = huge(1.0_dp); damp = 1.0_dp; damp_max = 1.0_dp; relax_loc = p%q_relax; n_damp = 0
    t_start = omp_get_wtime()

    do it = 1, maxit_loc
      it_out = it
      call compute_policies_central_3d(V, q, Bg, kg, ypot, Ffix, p, dB, dk, &
                                       SB, Sk, c, d, u)

      rq_prev = rq
      call compute_residuals_3d(V, q, u, d, SB, Sk, zup, zdn, dB, dk, &
                                p%rho, p%r, p%delta, p%lam, p%kappa, rV, rq)

      if (verbose .and. (it == 1 .or. mod(it, p%print_every) == 0 .or. (rV < tolV_loc .and. rq < tolq_loc))) then
        write(*,'(A,I5,A,F6.3,A,ES9.2,A,ES9.2,A,F6.3,A,F6.3,A,F6.1,A)') &
          ' step ', it, ' dt=', dt, ' resV=', rV, ' resq=', rq, &
          ' q=[', minval(q), ',', maxval(q), '] t=', omp_get_wtime()-t_start, 's'
        flush(6)
      end if

      if (rV < tolV_loc .and. rq < tolq_loc) then
        conv_out = .true.
        exit
      end if

      ! Stall control. The policy is explicit in (V, q), and at a large pseudo-time step the price and the
      ! policy can cycle instead of converging. Left alone, the residuals fall by the factor
      ! f = (1 + rho dt)^(-200) over a 200-step window, the decay of the slowest mode of the value equation.
      ! A window that achieves less than a quarter of that (in logs) has stalled: first under-relax the
      ! price update, then halve the step cap, and never again let the cap exceed 0.8 of the level that
      ! stalled. A window that achieves at least half of it lets the cap grow back toward that ceiling;
      ! a cap that only shrinks turns a converging iteration into thousands of small steps. None of this
      ! changes the fixed point: convergence is judged on the residuals of (V, q) themselves.
      met = max(rV / tolV_loc, rq / tolq_loc)
      win_best = min(win_best, met)
      if (mod(it, 200) == 0) then
        f_nat = (1.0_dp + p%rho * dt) ** (-200)
        if (it >= 400 .and. win_best > f_nat ** 0.25_dp * prev_best) then
          n_damp = n_damp + 1
          if (relax_loc > 0.5_dp) then
            relax_loc = 0.5_dp
          else
            damp_max = min(damp_max, 0.8_dp * damp)
            damp = max(0.05_dp, 0.5_dp * damp)
          end if
          if (verbose) then
            write(*,'(A,I5,A,F4.2,A,F6.3)') ' step ', it, ': stalled; price relaxation ', relax_loc, &
              ', step cap ', damp * dt_base
            flush(6)
          end if
        else if (damp < damp_max .and. win_best < sqrt(f_nat) * prev_best) then
          damp = min(damp_max, 1.5_dp * damp)
        end if
        prev_best = win_best
        win_best = huge(1.0_dp)
      end if

      ! Synchronized implicit time step (optional cap on dt_q if --dtqmax > 0)
      if (rV < 5.0e-4_dp .and. rq < 5.0e-4_dp) then
        dt_cap_now = dt_tail
        if (rq > 2.0_dp * rq_prev .and. dt > dt_base) then
          dt = max(dt_base, 0.5_dp * dt)
        else
          dt = min(dt * 1.03_dp, dt_cap_now)
        end if
      else
        dt = min(dt * p%dt_grow, dt_base)
      end if
      dt = min(dt, damp * dt_base)
      if (p%dt_q_max > 0.0_dp) then
        dt_q = min(dt, p%dt_q_max)
      else
        dt_q = dt
      end if
      inv_dt   = 1.0_dp / dt
      inv_dt_q = 1.0_dp / dt_q

      !$omp parallel do collapse(2) schedule(static) private(i,l,j)
      do i = 1, nB
        do l = 1, nk
          do j = 1, nz
            rhs_V(j,l,i) = u(j,l,i) + inv_dt * V(j,l,i)
            rhs_q(j,l,i) = (1.0_dp - d(j,l,i)) * coupon + inv_dt_q * q(j,l,i)
            cc_q(j,l,i)  = p%r + p%delta - p%kappa * coupon * d(j,l,i) + inv_dt_q
          end do
        end do
      end do
      !$omp end parallel do

      if (relax_loc < 1.0_dp - 1.0e-12_dp) q_prev = q

      call line_sweep_3d(p%rho + inv_dt, cc_q, .false., SB, Sk, zup, zdn, dB, dk, &
                         rhs_V, V, max(1.0e-11_dp, 1.0e-3_dp * rV), 25, p1, res1)
      call line_sweep_3d(0.0_dp, cc_q, .true., SB, Sk, zup, zdn, dB, dk, &
                         rhs_q, q, max(1.0e-11_dp, 1.0e-3_dp * rq), 25, p2, res2)
      passes_out = passes_out + p1 + p2

      !$omp parallel do collapse(2) schedule(static) private(i,l,j)
      do i = 1, nB
        do l = 1, nk
          do j = 1, nz
            if (relax_loc < 1.0_dp - 1.0e-12_dp) then
              q(j,l,i) = (1.0_dp - relax_loc) * q_prev(j,l,i) + relax_loc * q(j,l,i)
            end if
            q(j,l,i) = min(1.0_dp, max(1.0e-12_dp, q(j,l,i)))
          end do
        end do
      end do
      !$omp end parallel do
    end do

    call compute_policies_central_3d(V, q, Bg, kg, ypot, Ffix, p, dB, dk, &
                                     SB, Sk, c, d, u)
    call compute_residuals_3d(V, q, u, d, SB, Sk, zup, zdn, dB, dk, &
                              p%rho, p%r, p%delta, p%lam, p%kappa, rV_out, rq_out)

    if (present(SB_out))     SB_out     = SB
    if (present(Sk_out))     Sk_out     = Sk
    if (present(c_out))      c_out      = c
    if (present(d_out))      d_out      = d
    if (present(u_out))      u_out      = u

    deallocate(Ffix, zup, zdn, ypot, SB, Sk, c, d, u, rhs_V, rhs_q, cc_q, q_prev)
  end subroutine solve_pde_grid


  subroutine parse_cli(p, skip_mc)
    type(ModelParams), intent(inout) :: p
    logical,           intent(inout) :: skip_mc
    integer :: nargs, k
    character(len=256) :: arg, val

    nargs = command_argument_count()
    k = 1
    do while (k <= nargs)
      call get_command_argument(k, arg)
      if (trim(arg) == '--skip-mc') then
        skip_mc = .true.
        k = k + 1
        cycle
      end if
      if (k + 1 <= nargs) then
        call get_command_argument(k + 1, val)
        select case (trim(arg))
          case ('--nB');       read(val, *) p%nB
          case ('--nK', '--nk'); read(val, *) p%nk
          case ('--nz');       read(val, *) p%nz
          case ('--Bmax');     read(val, *) p%B_max
          case ('--Kmin', '--kmin'); read(val, *) p%k_min
          case ('--Kmax', '--kmax'); read(val, *) p%k_max
          case ('--rho');      read(val, *) p%rho
          case ('--delta');    read(val, *) p%delta
          case ('--kappa');    read(val, *) p%kappa
          case ('--g0');       read(val, *) p%g0
          case ('--g1');       read(val, *) p%g1
          case ('--g2');       read(val, *) p%g2
          case ('--ztilde');   read(val, *) p%ztilde
          case ('--rho-z', '--rhoz'); read(val, *) p%rho_z
          case ('--sig-eps', '--sigeps'); read(val, *) p%sig_eps
          case ('--alpha');    read(val, *) p%alpha
          case ('--delta-K', '--delta-k'); read(val, *) p%delta_k
          case ('--chi');      read(val, *) p%chi
          case ('--qfloor');   read(val, *) p%q_floor
          case ('--qband');    read(val, *) p%q_band
          case ('--lband');    read(val, *) p%l_band
          case ('--dt0');      read(val, *) p%dt0
          case ('--dtmax');    read(val, *) p%dt_max
          case ('--dtqmax');   read(val, *) p%dt_q_max
          case ('--qrelax');   read(val, *) p%q_relax
          case ('--maxit');    read(val, *) p%maxit
          case ('--tolV');     read(val, *) p%tolV
          case ('--tolq');     read(val, *) p%tolq
          case ('--print-every'); read(val, *) p%print_every
          case ('--paths');    read(val, *) p%n_paths
          case ('--seed');     read(val, *) p%seed
          case ('--SBcap');    read(val, *) p%SB_cap
          case ('--nsd');      read(val, *) p%n_sd
          case ('--years');    read(val, *) p%T_years
          case ('--out');      p%out_dir  = trim(val)
          case default
            write(*,'(A,A)') ' Unknown option: ', trim(arg)
        end select
        k = k + 2
      else
        k = k + 1
      end if
    end do
  end subroutine parse_cli


  subroutine write_meta_json(u, p, M, converged, iters, passes, rV, rq, &
                             erg_iters, erg_rinf, erg_rl2, t_solve, t_erg, t_mc, t_total, n_threads, skip_mc)
    integer,           intent(in) :: u, iters, passes, erg_iters, n_threads
    type(ModelParams), intent(in) :: p
    type(MomentsPack), intent(in) :: M
    logical,           intent(in) :: converged, skip_mc
    real(dp),          intent(in) :: rV, rq, erg_rinf, erg_rl2, t_solve, t_erg, t_mc, t_total

    write(u,'(A)') '{'
    write(u,'(A)') '  "grid": {'
    write(u,'(A,I0,A)') '    "nB": ', p%nB, ','
    write(u,'(A,I0,A)') '    "nK": ', p%nk, ','
    write(u,'(A,I0,A)') '    "nz": ', p%nz, ','
    write(u,'(A,ES22.15,A)') '    "B_min": ', p%B_min, ','
    write(u,'(A,ES22.15,A)') '    "B_max": ', p%B_max, ','
    write(u,'(A,ES22.15,A)') '    "K_min": ', p%k_min, ','
    write(u,'(A,ES22.15,A)') '    "K_max": ', p%k_max, ','
    write(u,'(A,ES22.15,A)') '    "z_min": ', -p%n_sd * p%sd_z, ','
    write(u,'(A,ES22.15)')   '    "z_max": ',  p%n_sd * p%sd_z
    write(u,'(A)') '  },'
    write(u,'(A)') '  "params": {'
    write(u,'(A,ES22.15,A)') '    "nu": ', p%nu, ','
    write(u,'(A,ES22.15,A)') '    "r": ', p%r, ','
    write(u,'(A,ES22.15,A)') '    "lam": ', p%lam, ','
    write(u,'(A,ES22.15,A)') '    "rho": ', p%rho, ','
    write(u,'(A,ES22.15,A)') '    "delta": ', p%delta, ','
    write(u,'(A,ES22.15,A)') '    "kappa": ', p%kappa, ','
    write(u,'(A,ES22.15,A)') '    "g0": ', p%g0, ','
    write(u,'(A,ES22.15,A)') '    "g1": ', p%g1, ','
    write(u,'(A,ES22.15,A)') '    "g2": ', p%g2, ','
    write(u,'(A,ES22.15,A)') '    "ztilde": ', p%ztilde, ','
    write(u,'(A,ES22.15,A)') '    "rho_z": ', p%rho_z, ','
    write(u,'(A,ES22.15,A)') '    "sig_eps": ', p%sig_eps, ','
    write(u,'(A,ES22.15,A)') '    "mu": ', p%mu, ','
    write(u,'(A,ES22.15,A)') '    "sigma": ', p%sigma, ','
    write(u,'(A,ES22.15,A)') '    "sd_z": ', p%sd_z, ','
    write(u,'(A,ES22.15,A)') '    "q_floor": ', p%q_floor, ','
    write(u,'(A,ES22.15,A)') '    "q_band": ', p%q_band, ','
    write(u,'(A,ES22.15,A)') '    "l_band": ', p%l_band, ','
    write(u,'(A,ES22.15,A)') '    "alpha": ', p%alpha, ','
    write(u,'(A,ES22.15,A)') '    "delta_K": ', p%delta_k, ','
    write(u,'(A,ES22.15,A)') '    "chi": ', p%chi, ','
    write(u,'(A,ES22.15,A)') '    "K_star": ', p%k_star, ','
    write(u,'(A,ES22.15)')   '    "A_prod": ', p%A_prod
    write(u,'(A)') '  },'
    write(u,'(A)') '  "solver": {'
    if (converged) then
      write(u,'(A)') '    "converged": true,'
    else
      write(u,'(A)') '    "converged": false,'
    end if
    write(u,'(A,I0,A)')      '    "iters": ', iters, ','
    write(u,'(A,I0,A)')      '    "sweep_passes": ', passes, ','
    write(u,'(A,ES22.15,A)') '    "resV": ', rV, ','
    write(u,'(A,ES22.15,A)') '    "resq": ', rq, ','
    write(u,'(A,I0,A)')      '    "erg_iters": ', erg_iters, ','
    write(u,'(A,ES22.15,A)') '    "erg_res_inf": ', erg_rinf, ','
    write(u,'(A,ES22.15,A)') '    "erg_res_l2": ', erg_rl2, ','
    write(u,'(A,F12.4,A)')   '    "t_solve_sec": ', t_solve, ','
    write(u,'(A,F12.4,A)')   '    "t_erg_sec": ', t_erg, ','
    write(u,'(A,F12.4,A)')   '    "t_mc_sec": ', t_mc, ','
    write(u,'(A,F12.4,A)')   '    "t_total_sec": ', t_total, ','
    write(u,'(A,I0)')        '    "omp_threads": ', n_threads
    write(u,'(A)') '  },'
    write(u,'(A)') '  "ergodic": {'
    write(u,'(A,ES22.15,A)') '    "B_mean": ', M%e_B_mean, ','
    write(u,'(A,ES22.15,A)') '    "K_mean": ', M%e_k_mean, ','
    write(u,'(A,ES22.15,A)') '    "Y_mean": ', M%e_Y_mean, ','
    write(u,'(A,ES22.15,A)') '    "c_mean": ', M%e_c_mean, ','
    write(u,'(A,ES22.15,A)') '    "I_mean": ', M%e_I_mean, ','
    write(u,'(A,ES22.15,A)') '    "I_Y_mean": ', M%e_IY_mean, ','
    write(u,'(A,ES22.15,A)') '    "I_Y_sd": ', M%e_IY_sd, ','
    write(u,'(A,ES22.15,A)') '    "K_Y_mean": ', M%e_kY_mean, ','
    write(u,'(A,ES22.15,A)') '    "debt_y_mean": ', M%e_debt_y_mean, ','
    write(u,'(A,ES22.15,A)') '    "debt_y_sd": ', M%e_debt_y_sd, ','
    write(u,'(A,ES22.15,A)') '    "ds_y_mean": ', M%e_ds_y_mean, ','
    write(u,'(A,ES22.15,A)') '    "ds_y_sd": ', M%e_ds_y_sd, ','
    write(u,'(A,ES22.15,A)') '    "dd_y_mean": ', M%e_dd_y_mean, ','
    write(u,'(A,ES22.15,A)') '    "spread_mean": ', M%e_spread_mean, ','
    write(u,'(A,ES22.15,A)') '    "spread_sd": ', M%e_spread_sd, ','
    write(u,'(A,ES22.15,A)') '    "pd_point_freq": ', M%e_pd_point_freq, ','
    write(u,'(A,ES22.15,A)') '    "d_mean_cond": ', M%e_d_mean_cond, ','
    write(u,'(A,ES22.15,A)') '    "dc_y_mean_cond": ', M%e_dc_y_mean_cond, ','
    write(u,'(A,ES22.15,A)') '    "c_sd_rel": ', M%e_c_sd_rel, ','
    write(u,'(A,ES22.15,A)') '    "corr_spread_y": ', M%e_corr_spread_y, ','
    write(u,'(A,ES22.15,A)') '    "corr_spread_debt": ', M%e_corr_spread_debt, ','
    write(u,'(A,ES22.15,A)') '    "mass_B_top2": ', M%e_mass_B_top2, ','
    write(u,'(A,ES22.15,A)') '    "mass_B_top10": ', M%e_mass_B_top10, ','
    write(u,'(A,ES22.15,A)') '    "mass_K_lo2": ', M%e_mass_k_lo2, ','
    write(u,'(A,ES22.15,A)') '    "mass_K_hi2": ', M%e_mass_k_hi2, ','
    write(u,'(A,ES22.15,A)') '    "mass_full_def": ', M%e_mass_full_def, ','
    write(u,'(A,ES22.15,A)') '    "mass_fd_issuing": ', M%e_mass_fd_issuing, ','
    write(u,'(A,ES22.15,A)') '    "mass_std_binds": ', M%e_mass_std_binds, ','
    write(u,'(A,ES22.15,A)') '    "max_B_mass": ', M%e_max_B_mass, ','
    write(u,'(A,ES22.15,A)') '    "min_K_mass": ', M%e_min_k_mass, ','
    write(u,'(A,ES22.15)')   '    "max_K_mass": ', M%e_max_k_mass
    write(u,'(A)') '  },'
    write(u,'(A)') '  "mc": {'
    if (skip_mc) then
      write(u,'(A)') '    "enabled": false'
    else
      write(u,'(A)') '    "enabled": true,'
      write(u,'(A,I0,A)')      '    "n_paths": ', p%n_paths, ','
      write(u,'(A,I0,A)')      '    "T_years": ', p%T_years, ','
      write(u,'(A,ES22.15,A)') '    "pd_freq": ', M%s_pd_freq, ','
      write(u,'(A,ES22.15,A)') '    "pd_freq_sd": ', M%s_pd_freq_sd, ','
      write(u,'(A,ES22.15,A)') '    "pd_mean_cond": ', M%s_pd_mean_cond, ','
      write(u,'(A,ES22.15,A)') '    "pd_mean_cond_sd": ', M%s_pd_mean_cond_sd, ','
      write(u,'(A,ES22.15,A)') '    "pd_sd_cond": ', M%s_pd_sd_cond, ','
      write(u,'(A,ES22.15,A)') '    "debt_y_mean": ', M%s_debt_y_mean, ','
      write(u,'(A,ES22.15,A)') '    "debt_y_sd": ', M%s_debt_y_sd, ','
      write(u,'(A,ES22.15,A)') '    "ds_y_mean": ', M%s_ds_y_mean, ','
      write(u,'(A,ES22.15,A)') '    "ds_y_sd": ', M%s_ds_y_sd, ','
      write(u,'(A,ES22.15,A)') '    "dd_y_mean": ', M%s_dd_y_mean, ','
      write(u,'(A,ES22.15,A)') '    "spread_mean": ', M%s_spread_mean, ','
      write(u,'(A,ES22.15,A)') '    "spread_sd": ', M%s_spread_sd, ','
      write(u,'(A,ES22.15,A)') '    "y_persist": ', M%s_y_persist, ','
      write(u,'(A,ES22.15,A)') '    "y_sd": ', M%s_y_sd, ','
      write(u,'(A,ES22.15,A)') '    "c_sd_rel": ', M%s_c_sd_rel, ','
      write(u,'(A,ES22.15,A)') '    "dc_y_mean_cond": ', M%s_dc_y_mean_cond, ','
      write(u,'(A,ES22.15,A)') '    "dc_y_sd_cond": ', M%s_dc_y_sd_cond, ','
      write(u,'(A,ES22.15,A)') '    "corr_spread_y": ', M%s_corr_spread_y, ','
      write(u,'(A,ES22.15,A)') '    "corr_spread_debt": ', M%s_corr_spread_debt, ','
      write(u,'(A,ES22.15,A)') '    "K_mean": ', M%s_k_mean, ','
      write(u,'(A,ES22.15,A)') '    "K_y_mean": ', M%s_k_y_mean, ','
      write(u,'(A,ES22.15,A)') '    "i_y_mean": ', M%s_i_y_mean, ','
      write(u,'(A,ES22.15,A)') '    "i_y_sd": ', M%s_i_y_sd, ','
      write(u,'(A,ES22.15,A)') '    "i_sd_rel": ', M%s_i_sd_rel, ','
      write(u,'(A,ES22.15,A)') '    "log_i_sd_rel": ', M%s_log_i_sd_rel, ','
      write(u,'(A,ES22.15,A)') '    "corr_i_y": ', M%s_corr_i_y, ','
      write(u,'(A,ES22.15,A)') '    "corr_i_spread": ', M%s_corr_i_spread, ','
      write(u,'(A,ES22.15,A)') '    "corr_K_B": ', M%s_corr_k_B, ','
      write(u,'(A,ES22.15,A)') '    "corr_K_spread": ', M%s_corr_k_spread, ','
      write(u,'(A,ES22.15,A)') '    "y_mean": ', M%s_y_mean, ','
      write(u,'(A,ES22.15)')   '    "y_pot_mean": ', M%s_y_pot_mean
    end if
    write(u,'(A)') '  }'
    write(u,'(A)') '}'
  end subroutine write_meta_json

end program partial_capital
