! Per-call controls for the established, non-reentrant RV backend.
module rv_optimizer_state
    implicit none
    real(8) :: rvopt(9)
    integer :: opt_evals = 0
    logical :: opt_active = .false.
    logical :: rv_gr_dynamics = .false.
    logical :: opt_covariance_active = .false.
    real(8) :: rv_stellar_mass = 1.d0, opt_deadline = 0.d0
    logical :: rv_constraints_active = .false.
    real(8) :: rv_units(200), rv_lower(200), rv_upper(200), rv_priors(200, 6)
    real(8) :: rv_physical_lower(200), rv_physical_upper(200)
    real(8) :: rv_angular_priors(200, 3), rv_log_prior = 0.d0, rv_log_posterior = 0.d0
    logical :: rv_signed_e(200) = .false.
    logical :: rv_angles(200) = .false., rv_periodic(200) = .false.
    integer :: rv_prior_flags(200) = 0, rv_orbit_stride = 6, rv_orbit_count = 0, rv_orbit_hkl = 0
contains

    ! Reset per-fit controls so one fitting call cannot inherit the last fit's
    ! time budget, covariance state or constraint switches.
    subroutine configure_optimizer(options)
        real(8), optional, intent(in) :: options(9)
        rvopt = [0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 1.d0, 0.001d0, 1.d0, 1.d-6]
        if (present(options)) then
            where (options > 0.d0) rvopt = options
        endif
        opt_evals = 0
        opt_active = .true.
        opt_deadline = 0.d0
        rv_gr_dynamics = .false.
        opt_covariance_active = .false.
        rv_constraints_active = .false.
    end subroutine
    subroutine set_optimizer_deadline(seconds)
        real(4), intent(in) :: seconds
        real(8) :: now
        if (seconds <= 0.0) then
            return
        endif
        call cpu_time(now)
        opt_deadline = now + dble(seconds)
    end subroutine set_optimizer_deadline

    logical function deadline_reached()
        real(8) :: now
        deadline_reached = .false.
        if (opt_deadline <= 0.d0) then
            return
        endif
        call cpu_time(now)
        deadline_reached = now >= opt_deadline
    end function deadline_reached

    logical function budget_reached()
        budget_reached = .false.
        if (.not.opt_active .and. .not.opt_covariance_active) then
            return
        endif
        budget_reached = deadline_reached()
        if (rvopt(2) > 0.d0) then
            budget_reached = budget_reached .or. opt_evals >= int(rvopt(2))
        endif
    end function budget_reached

    subroutine unavailable_covariance(covar, ia, ma)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        integer, intent(in) :: ia(200), ma
        real(8), intent(out) :: covar(200, 200)
        integer :: i
        covar = 0.d0
        do i = 1, ma
            if (ia(i).ne.0) then
                covar(i, i) = ieee_value(0.d0, ieee_quiet_nan)
            endif
        enddo
    end subroutine unavailable_covariance

    subroutine invert_lm_information(matrix, n, leading, valid)
        ! A finite fitted curve remains usable when its covariance is undefined.
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        integer, intent(in) :: n, leading
        real(8), intent(inout) :: matrix(leading, leading)
        logical, intent(out) :: valid
        real(8) :: scales(n), factor(n, n), rhs(n, 1), pivot, tolerance
        integer :: i, j, rv_status
        common / RVERROR / rv_status

        valid = .false.
        if (n.eq.0) then
            valid = .true.
            return
        endif
        if (.not.all(ieee_is_finite(matrix(1:n, 1:n)))) then
            return
        endif
        do i = 1, n
            if (matrix(i, i) <= 0.d0) then
                return
            endif
            scales(i) = sqrt(matrix(i, i))
        enddo
        do j = 1, n
            do i = 1, n
                matrix(i, j) = matrix(i, j) / scales(i) / scales(j)
            enddo
        enddo

        ! Check rank in dimensionless coordinates: orbital units span many
        ! orders of magnitude. Damping can solve a step even when the final
        ! undamped information has an unconstrained phase combination.
        factor = 0.d0
        tolerance = 128.d0 * epsilon(1.d0) * dble(n)
        do i = 1, n
            pivot = matrix(i, i) - sum(factor(i, 1:i - 1) ** 2)
            if (pivot <= tolerance) then
                return
            endif
            factor(i, i) = sqrt(pivot)
            do j = i + 1, n
                factor(j, i) = (matrix(j, i) - &
                    sum(factor(j, 1:i - 1) * factor(i, 1:i - 1))) / factor(i, i)
            enddo
        enddo

        rhs = 0.d0
        call rv_gaussj(matrix, n, leading, rhs, 1, n)
        if (rv_status.ne.0) then
            rv_status = 0
            return
        endif
        do j = 1, n
            do i = 1, n
                matrix(i, j) = matrix(i, j) / scales(i) / scales(j)
            enddo
        enddo
        valid = all(ieee_is_finite(matrix(1:n, 1:n)))
    end subroutine invert_lm_information

    real(8) function normal_logcdf(x) result(value)
        real(8), intent(in) :: x
        real(8) :: term, series, previous
        integer :: k
        if (x >= -10.d0) then
            value = log(0.5d0 * erfc( -x / sqrt(2.d0)))
        else
            series = 1.d0
            term = 1.d0
            do k = 1, 100
                previous = term
                term = -term * dble(2 * k - 1) / (x * x)
                if (abs(term) >= abs(previous)) then
                    exit
                endif
                series = series + term
                if (abs(term) < epsilon(1.d0) * abs(series)) then
                    exit
                endif
            enddo
            value = -0.5d0 * x * x - log( -x) - 0.91893853320467274178d0 + log(series)
        endif
    end function

    recursive real(8) function normal_loginterval(a, b) result(value)
        real(8), intent(in) :: a, b
        real(8) :: high, difference
        if (a >= 0.d0) then
            value = normal_loginterval( -b, -a)
        elseif (b <= 0.d0) then
            high = normal_logcdf(b)
            difference = normal_logcdf(a) - high
            if (difference < - 0.6931471805599453d0) then
                value = high + log(1.d0 - exp(difference))
            else
                value = high + log(2.d0 * sinh( -difference / 2.d0)) + difference / 2.d0
            endif
        else
            value = log(0.5d0 * (erf(b / sqrt(2.d0)) - erf(a / sqrt(2.d0))))
        endif
    end function


    ! Sum the Gaussian images separated by one angular period. Return the
    ! penalty and its first two derivatives for fitting and covariance.
    subroutine wrapped_normal_terms(value, mean, sigma, lower, upper, penalty, gradient, curvature, valid)
        ! Density with respect to degrees, normalized over the hard interval.
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        real(8), intent(in) :: value, mean, sigma, lower, upper
        real(8), intent(out) :: penalty, gradient, curvature
        logical, intent(out) :: valid
        real(8) :: low, high, center, position, frequency, coefficient, phase, density, first, second, norm
        real(8) :: distance, exponent, maximum, total, moment, variance, lognorm, weight
        integer :: k, count
        valid = .false.
        penalty = 0.d0
        gradient = 0.d0
        curvature = 0.d0
        if (.not.all(ieee_is_finite([value, mean, sigma]))) then
            return
        endif
        low = lower
        high = upper
        ! Direct legacy callers can omit limits; normalize on one revolution.
        if (.not.ieee_is_finite(low) .and. .not.ieee_is_finite(high)) then
            low = 0.d0
            high = 360.d0
        endif
        if (.not.all(ieee_is_finite([low, high]))) then
            return
        endif
        if (sigma <= 0.d0 .or. low >= high) then
            return
        endif
        center = low + modulo(mean - low, 360.d0)
        position = low + modulo(value - low, 360.d0)
        if (sigma >= 60.d0) then
            density = 1.d0
            first = 0.d0
            second = 0.d0
            norm = high - low
            do k = 1, 16
                frequency = dble(k) * 2.d0 * acos( -1.d0) / 360.d0
                coefficient = exp( -0.5d0 * (sigma * frequency) ** 2)
                phase = frequency * (position - center)
                density = density + 2.d0 * coefficient * cos(phase)
                first = first - 2.d0 * coefficient * frequency * sin(phase)
                second = second - 2.d0 * coefficient * frequency ** 2 * cos(phase)
                norm = norm + 2.d0 * coefficient * (sin(frequency * (high - center)) - &
                    sin(frequency * (low - center))) / frequency
            enddo
            if (density <= 0.d0 .or. norm <= 0.d0) then
                return
            endif
            penalty = -log(density) + log(norm)
            gradient = -first / density
            curvature = (first / density) ** 2 - second / density
        else
            count = ceiling((high - low) / 360.d0) + 2
            maximum = -huge(1.d0)
            lognorm = -huge(1.d0)
            do k = -count, count
                distance = position - center - 360.d0 * dble(k)
                maximum = max(maximum, -0.5d0 * (distance / sigma) ** 2)
                exponent = normal_loginterval((low - center - 360.d0 * k) / sigma, &
                    (high - center - 360.d0 * k) / sigma)
                lognorm = max(lognorm, exponent)
            enddo
            total = 0.d0
            moment = 0.d0
            variance = 0.d0
            norm = 0.d0
            do k = -count, count
                distance = position - center - 360.d0 * dble(k)
                weight = exp( -0.5d0 * (distance / sigma) ** 2 - maximum)
                total = total + weight
                moment = moment + weight * distance
                variance = variance + weight * distance ** 2
                exponent = normal_loginterval((low - center - 360.d0 * k) / sigma, &
                    (high - center - 360.d0 * k) / sigma)
                norm = norm + exp(exponent - lognorm)
            enddo
            penalty = -maximum - log(total) + log(sigma) + 0.91893853320467274178d0 + lognorm + log(norm)
            gradient = moment / total / sigma ** 2
            curvature = 1.d0 / sigma ** 2 - (variance / total - (moment / total) ** 2) / sigma ** 4
        endif
        valid = all(ieee_is_finite([penalty, gradient, curvature]))
    end subroutine wrapped_normal_terms

    real(8) function rv_reduced_chi2(chisq, ndata, mfit)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        real(8), intent(in) :: chisq
        integer, intent(in) :: ndata, mfit
        rv_reduced_chi2 = ieee_value(0.d0, ieee_quiet_nan)
        if (ndata > mfit) then
            rv_reduced_chi2 = chisq / dble(ndata - mfit)
        endif
    end function rv_reduced_chi2
    subroutine configure_rv_priors(bounds, priors, angular, a, ia, ma, npl, ndset, hkl, mode)
        use, intrinsic :: ieee_arithmetic
        real(8), optional, intent(in) :: bounds(200, 2), priors(200, 6), angular(200, 3)
        real(8), intent(inout) :: a(200)
        integer, intent(in) :: ia(200), ma, npl, ndset, hkl
        character( * ), intent(in) :: mode
        integer :: i, j, stride, rv_status
        real(8) :: pi, tolerance, penalty, gradient(200), curvature(200)
        logical :: valid
        common / RVERROR / rv_status

        ! f2py supplies zero-filled optional arrays when Python omits them.
        rv_constraints_active = .false.
        if (present(bounds)) then
            rv_constraints_active = any(bounds.ne.0.d0)
        endif
        if (present(priors)) then
            rv_constraints_active = rv_constraints_active .or. any(priors(:, 3).ne.0.d0) &
                .or. any(priors(:, 6).ne.0.d0)
        endif
        if (present(angular)) then
            rv_constraints_active = rv_constraints_active .or. any(angular(:, 1).ne.0.d0)
        endif
        rv_signed_e = .false.
        rv_angles = .false.
        rv_periodic = .false.
        rv_units = 1.d0
        rv_lower = ieee_value(0.d0, ieee_negative_inf)
        rv_upper = ieee_value(0.d0, ieee_positive_inf)
        rv_physical_lower = rv_lower
        rv_physical_upper = rv_upper
        rv_priors = 0.d0
        rv_angular_priors = 0.d0
        rv_prior_flags = 0
        rv_prior_flags(1:ma) = ia(1:ma)
        rv_log_prior = 0.d0
        rv_log_posterior = 0.d0
        if (.not.rv_constraints_active) then
            return
        endif

        ! Match the element reader/writers' degree/radian convention.
        pi = 3.14159265358979d0
        rv_orbit_count = npl
        rv_orbit_hkl = hkl
        stride = 6
        if (mode.eq.'amoeba_dyn' .or. mode.eq.'lm_dyn') then
            stride = 7
        endif
        rv_orbit_stride = stride
        do i = 1, npl
            j = stride * (i - 1)
            if (stride.eq.7) then
                rv_units(j + 2) = 1.d0 / 86400.d0
            endif
            if (hkl.eq.0) then
                rv_angles(j + 4) = .true.
            endif
            rv_angles(j + 5) = .true.
            if (stride.eq.7) then
                rv_angles(j + 7) = .true.
            endif
            if (hkl.eq.0) then
                rv_units(j + 4) = 180.d0 / pi
            endif
            rv_units(j + 5:j + stride) = 180.d0 / pi
        enddo
        if (present(priors)) then
            rv_priors = priors
        endif
        if (present(angular)) then
            rv_angular_priors = angular
        endif
        if (present(bounds)) then
            if (any(bounds.ne.0.d0)) then
                rv_physical_lower = bounds(:, 1)
                rv_physical_upper = bounds(:, 2)
                rv_lower = rv_physical_lower / rv_units
                rv_upper = rv_physical_upper / rv_units
            endif
        endif

        do i = 1, ma
            if (rv_angles(i) .and. ieee_is_finite(rv_physical_lower(i)) &
                    .and. ieee_is_finite(rv_physical_upper(i))) then
                rv_periodic(i) = abs(rv_physical_upper(i) - rv_physical_lower(i) - 360.d0) < 1.d-10 &
                    .and. rv_priors(i, 6) == 0.d0
            endif
            if (ia(i).eq.0) then
                cycle
            endif
            if (ieee_is_nan(rv_lower(i)) .or. ieee_is_nan(rv_upper(i))) then
                goto 900
            endif
            if (rv_lower(i) >= rv_upper(i)) then
                goto 900
            endif
            if (.not.all(ieee_is_finite(rv_priors(i, :)))) then
                goto 900
            endif
            if (.not.all(ieee_is_finite(rv_angular_priors(i, :)))) then
                goto 900
            endif
            if (rv_priors(i, 3).ne.0.d0 .and. rv_priors(i, 2) <= 0.d0) then
                goto 900
            endif
            if (rv_priors(i, 6).ne.0.d0) then
                if (rv_priors(i, 4) <= 0.d0 .or. rv_priors(i, 5) <= rv_priors(i, 4)) then
                    goto 900
                endif
            endif
            if (rv_angular_priors(i, 1).ne.0.d0) then
                if (rv_angular_priors(i, 1) /= 1.d0 .and. rv_angular_priors(i, 1) /= 2.d0) then
                    goto 900
                endif
                if (rv_priors(i, 3).ne.0.d0 .or. rv_priors(i, 6).ne.0.d0) then
                    goto 900
                endif
                if (rv_angular_priors(i, 2) < 0.d0 .or. rv_angular_priors(i, 3) > 180.d0) then
                    goto 900
                endif
                rv_lower(i) = max(rv_lower(i), rv_angular_priors(i, 2) / rv_units(i))
                rv_upper(i) = min(rv_upper(i), rv_angular_priors(i, 3) / rv_units(i))
                if (rv_lower(i) >= rv_upper(i)) then
                    goto 900
                endif
                rv_physical_lower(i) = max(rv_physical_lower(i), rv_angular_priors(i, 2))
                rv_physical_upper(i) = min(rv_physical_upper(i), rv_angular_priors(i, 3))
                rv_angular_priors(i, 2:3) = [rv_physical_lower(i), rv_physical_upper(i)]
            endif
            ! Snap only conversion-sized roundoff, never an inadmissible start.
            tolerance = 16.d0 * epsilon(1.d0) * max(1.d0, abs(a(i)))
            if (a(i) < rv_lower(i) .and. rv_lower(i) - a(i) <= tolerance) then
                a(i) = rv_lower(i)
            endif
            if (a(i) > rv_upper(i) .and. a(i) - rv_upper(i) <= tolerance) then
                a(i) = rv_upper(i)
            endif
            if (a(i) < rv_lower(i) .or. a(i) > rv_upper(i)) then
                goto 900
            endif
        enddo
        call rv_prior_terms(a, ma, penalty, gradient, curvature, valid)
        if (.not.valid) then
            goto 900
        endif
        ! A signed internal e crosses the circular orbit without changing
        ! physical bounds. Both compensating angles must be free full circles.
        if (hkl == 0) then
            do i = 1, npl
                j = stride * (i - 1)
                rv_signed_e(j + 3) = ia(j + 3) /= 0 .and. ia(j + 4) /= 0 .and. ia(j + 5) /= 0 &
                    .and. rv_periodic(j + 4) .and. rv_periodic(j + 5) &
                    .and. rv_physical_lower(j + 3) == 0.d0 .and. rv_priors(j + 3, 6) == 0.d0
                if (rv_signed_e(j + 3)) then
                    rv_lower(j + 3) = -rv_upper(j + 3)
                endif
            enddo
        endif
        where (rv_periodic)
            rv_lower = ieee_value(0.d0, ieee_negative_inf)
            rv_upper = ieee_value(0.d0, ieee_positive_inf)
        endwhere
        return
900 continue
        rv_status = 8
    end subroutine configure_rv_priors


    ! Convert signed optimizer trials to the physical positive-e orbit.
    subroutine rv_canonicalize_signed(a, ma)
        integer, intent(in) :: ma
        real(8), intent(inout) :: a(ma)
        integer :: i, j
        real(8) :: pi
        if (.not.rv_constraints_active) then
            return
        endif
        pi = acos(-1.d0)
        do i = 1, rv_orbit_count
            j = rv_orbit_stride * (i - 1)
            if (.not.rv_signed_e(j + 3) .or. a(j + 3) >= 0.d0) then
                cycle
            endif
            a(j + 3) = -a(j + 3)
            a(j + 4) = a(j + 4) + pi
            a(j + 5) = a(j + 5) - pi
            a(j + 4:j + 5) = (rv_physical_lower(j + 4:j + 5) &
                + modulo(a(j + 4:j + 5) * rv_units(j + 4:j + 5) &
                - rv_physical_lower(j + 4:j + 5), 360.d0)) / rv_units(j + 4:j + 5)
        enddo
    end subroutine rv_canonicalize_signed

    ! Evaluate prior penalties in physical units. The optimizer adds these
    ! terms to its objective and to the local information matrix.
    subroutine rv_prior_terms(a, ma, penalty, gradient, curvature, valid)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        integer, intent(in) :: ma
        real(8), intent(in) :: a(ma)
        real(8), intent(out) :: penalty, gradient(200), curvature(200)
        logical, intent(out) :: valid
        real(8) :: value, deviation, radians, sine, norm, angle_scale, low, high
        real(8) :: angular_penalty, angular_gradient, angular_curvature
        logical :: angular_valid
        integer :: i

        penalty = 0.d0
        gradient = 0.d0
        curvature = 0.d0
        valid = .true.
        if (.not.rv_constraints_active) then
            return
        endif
        valid = .false.
        if (.not.rv_valid_orbits(a, ma)) then
            return
        endif
        angle_scale = acos( -1.d0) / 180.d0
        do i = 1, ma
            if (rv_prior_flags(i).eq.0) then
                cycle
            endif
            if (.not.ieee_is_finite(a(i))) then
                return
            endif
            if (.not.rv_periodic(i)) then
                if (a(i) < rv_lower(i) .or. a(i) > rv_upper(i)) then
                    return
                endif
            endif
            value = a(i) * rv_units(i)
            if (rv_periodic(i)) then
                value = rv_physical_lower(i) + modulo(value - rv_physical_lower(i), 360.d0)
            endif
            if (rv_priors(i, 3).ne.0.d0) then
                if (rv_angles(i)) then
                    call wrapped_normal_terms(value, rv_priors(i, 1), rv_priors(i, 2), &
                        rv_physical_lower(i), rv_physical_upper(i), angular_penalty, &
                        angular_gradient, angular_curvature, angular_valid)
                    if (.not.angular_valid) then
                        return
                    endif
                    penalty = penalty + angular_penalty
                    gradient(i) = gradient(i) + angular_gradient * rv_units(i)
                    curvature(i) = curvature(i) + angular_curvature * rv_units(i) ** 2
                else
                    deviation = (value - rv_priors(i, 1)) / rv_priors(i, 2)
                    penalty = penalty + 0.5d0 * deviation ** 2 + log(rv_priors(i, 2)) + 0.91893853320467274178d0
                    gradient(i) = gradient(i) + deviation * rv_units(i) / rv_priors(i, 2)
                    curvature(i) = curvature(i) + (rv_units(i) / rv_priors(i, 2)) ** 2
                endif
            endif
            if (rv_priors(i, 6).ne.0.d0) then
                if (value <= 0.d0) then
                    return
                endif
                penalty = penalty + log(value) + log(log(rv_priors(i, 5)) - log(rv_priors(i, 4)))
                gradient(i) = gradient(i) + rv_units(i) / value
                curvature(i) = curvature(i) - (rv_units(i) / value) ** 2
            endif
            if (rv_angular_priors(i, 1).ne.0.d0) then
                if (value <= 0.d0 .or. value >= 180.d0) then
                    return
                endif
                radians = value * angle_scale
                sine = sin(radians)
                low = rv_angular_priors(i, 2) * angle_scale
                high = rv_angular_priors(i, 3) * angle_scale
                norm = 2.d0 * sin((low + high) / 2.d0) * sin((high - low) / 2.d0)
                penalty = penalty - log(sine) - log(angle_scale) + log(norm)
                gradient(i) = gradient(i) - rv_units(i) * angle_scale * cos(radians) / sine
                curvature(i) = curvature(i) + (rv_units(i) * angle_scale / sine) ** 2
            endif
        enddo
        valid = ieee_is_finite(penalty) .and. all(ieee_is_finite(gradient)) &
            .and. all(ieee_is_finite(curvature))
    end subroutine rv_prior_terms

    logical function rv_valid_orbits(a, ma) result(valid)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        integer, intent(in) :: ma
        real(8), intent(in) :: a(ma)
        integer :: i, j
        real(8) :: eccentricity
        valid = .true.
        if (.not.rv_constraints_active) then
            return
        endif
        do i = 1, rv_orbit_count
            j = rv_orbit_stride * (i - 1)
            if (.not.all(ieee_is_finite(a(j + 1:j + rv_orbit_stride)))) then
                valid = .false.
                return
            endif
            eccentricity = a(j + 3)
            if (rv_signed_e(j + 3)) then
                eccentricity = abs(eccentricity)
            endif
            if (rv_orbit_hkl.ne.0) then
                eccentricity = sqrt(a(j + 3) ** 2 + a(j + 4) ** 2)
            endif
            if (a(j + 2) <= 0.d0 .or. eccentricity < 0.d0 .or. eccentricity >= 1.d0) then
                valid = .false.
                return
            endif
        enddo
    end function rv_valid_orbits

    subroutine rv_project_free(values, ia, ma, ndim, origin)
        integer, intent(in) :: ma, ndim, ia(ma)
        real(8), intent(inout) :: values(ndim)
        real(8), optional, intent(in) :: origin(ndim)
        integer :: i, j
        real(8) :: displacement
        if (.not.rv_constraints_active) then
            return
        endif
        j = 0
        do i = 1, ma
            if (ia(i).eq.0) then
                cycle
            endif
            j = j + 1
            if (present(origin)) then
                displacement = values(j) - origin(j)
                ! Build an inward simplex edge when its initial edge points out.
                if (values(j) < rv_lower(i) .or. values(j) > rv_upper(i)) then
                    values(j) = origin(j) - displacement
                endif
            endif
            values(j) = max(rv_lower(i), min(rv_upper(i), values(j)))
        enddo
    end subroutine rv_project_free

    subroutine rv_add_prior_matrix(a, ia, ma, chisq, alpha, beta, nalp)
        integer, intent(in) :: ma, nalp, ia(ma)
        real(8), intent(in) :: a(ma)
        real(8), intent(inout) :: chisq, alpha(nalp, nalp), beta(ma)
        real(8) :: penalty, gradient(200), curvature(200), positive_curvature
        logical :: valid
        integer :: i, j
        call rv_prior_terms(a, ma, penalty, gradient, curvature, valid)
        if (.not.valid) then
            chisq = huge(1.d0) / 100.d0
            return
        endif
        chisq = chisq + 2.d0 * penalty
        j = 0
        do i = 1, ma
            if (ia(i).eq.0) then
                cycle
            endif
            j = j + 1
            beta(j) = beta(j) - gradient(i)
            ! A positive local model gives a descent step for concave log priors.
            positive_curvature = max(0.d0, curvature(i))
            alpha(j, j) = alpha(j, j) + positive_curvature
        enddo
    end subroutine rv_add_prior_matrix

    subroutine rv_covariance_prior(a, ia, ma, matrix, ndim, leading)
        integer, intent(in) :: ma, ndim, leading, ia(ma)
        real(8), intent(in) :: a(ma)
        real(8), intent(inout) :: matrix(leading, leading)
        real(8) :: penalty, gradient(200), curvature(200)
        integer :: i, j
        logical :: valid
        if (.not.rv_constraints_active) then
            return
        endif
        call rv_prior_terms(a, ma, penalty, gradient, curvature, valid)
        j = 0
        do i = 1, ma
            if (ia(i).eq.0) then
                cycle
            endif
            j = j + 1
            ! Restore the exact prior curvature for the posterior covariance.
            matrix(j, j) = matrix(j, j) + min(0.d0, curvature(i))
        enddo
    end subroutine rv_covariance_prior

    subroutine rv_publish_prior(a, ia, ma, loglik, covar)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_negative_inf
        integer, intent(in) :: ma, ia(200)
        real(8), intent(in) :: a(200), loglik
        real(8), intent(inout) :: covar(200, 200)
        real(8) :: penalty, gradient(200), curvature(200), tolerance
        integer :: i
        logical :: valid
        call rv_prior_terms(a, ma, penalty, gradient, curvature, valid)
        rv_log_prior = -penalty
        if (.not.valid) then
            rv_log_prior = ieee_value(0.d0, ieee_negative_inf)
        endif
        rv_log_posterior = loglik + rv_log_prior
        if (.not.rv_constraints_active) then
            return
        endif
        do i = 1, ma
            if (ia(i).eq.0) then
                cycle
            endif
            tolerance = 1.d-8 * max(1.d0, abs(a(i)))
            if (a(i) - rv_lower(i) <= tolerance .or. rv_upper(i) - a(i) <= tolerance) then
                ! A symmetric Gaussian error is unavailable at an active bound.
                covar(i, i) = ieee_value(0.d0, ieee_quiet_nan)
            endif
        enddo
    end subroutine rv_publish_prior

    real(8) function rv_bound_output(value, index) result(reported)
        real(8), intent(in) :: value
        integer, intent(in) :: index
        real(8) :: tolerance
        reported = value
        if (.not.rv_constraints_active) then
            return
        endif
        if (rv_prior_flags(index).eq.0) then
            return
        endif
        if (rv_periodic(index)) then
            reported = rv_physical_lower(index) + modulo(value - rv_physical_lower(index), 360.d0)
            return
        endif
        tolerance = 64.d0 * epsilon(1.d0) * max(1.d0, abs(value))
        if (value < rv_physical_lower(index)) then
            if (rv_physical_lower(index) - value <= tolerance) then
                reported = rv_physical_lower(index)
            endif
        elseif (value > rv_physical_upper(index)) then
            if (value - rv_physical_upper(index) <= tolerance) then
                reported = rv_physical_upper(index)
            endif
        endif
    end function rv_bound_output

    subroutine rv_bound_results(planets, offsets, jitters, summary, npl, ndset, mode)
        integer, intent(in) :: npl, ndset
        real(8), intent(inout) :: planets(npl, 17, 2), offsets(ndset, 2), jitters(ndset, 2)
        real(8), intent(inout) :: summary(9 + 2 * npl)
        character( * ), intent(in) :: mode
        integer :: i, j, index, stride, column, base
        if (.not.rv_constraints_active) then
            return
        endif
        stride = rv_orbit_stride
        do i = 1, npl
            do j = 1, stride
                index = stride * (i - 1) + j
                column = j
                if (stride.eq.6 .and. j.eq.6) then
                    column = 8
                endif
                planets(i, column, 1) = rv_bound_output(planets(i, column, 1), index)
            enddo
        enddo
        base = stride * npl
        do i = 1, ndset
            offsets(i, 1) = rv_bound_output(offsets(i, 1), base + i)
        enddo
        base = base + ndset
        if (mode.eq.'amoeba' .or. mode.eq.'amoeba_dyn') then
            do i = 1, ndset
                jitters(i, 1) = rv_bound_output(jitters(i, 1), base + i)
            enddo
            base = base + ndset
        endif
        summary(1) = rv_bound_output(summary(1), base + 1)
        summary(3) = rv_bound_output(summary(3), base + 2)
    end subroutine rv_bound_results


    ! Solve the damped LM system on the feasible coordinates. Parameters at
    ! a hard limit may move inward again when the gradient changes direction.
    subroutine rv_bounded_lm_step(matrix, rhs, a, ia, ma, ndim, leading, success)
        integer, intent(in) :: ma, ndim, leading, ia(ma)
        real(8), intent(in) :: matrix(leading, leading), a(ma)
        real(8), intent(inout) :: rhs(ma)
        logical, intent(out) :: success
        real(8) :: reduced(200, 200), residual(200), direction(200), solution(200)
        real(8) :: low(200), high(200), target(200), alpha, fraction, violation, worst
        integer :: active(200), i, j, iteration, hit, release, rv_status
        common / RVERROR / rv_status

        success = .false.
        j = 0
        do i = 1, ma
            if (ia(i).eq.0) then
                cycle
            endif
            j = j + 1
            low(j) = rv_lower(i) - a(i)
            high(j) = rv_upper(i) - a(i)
        enddo
        target(1:ndim) = rhs(1:ndim)
        solution = 0.d0
        active = 0
        do iteration = 1, 10 * ndim + 10
            reduced(1:ndim, 1:ndim) = matrix(1:ndim, 1:ndim)
            residual(1:ndim) = target(1:ndim) - matmul(matrix(1:ndim, 1:ndim), solution(1:ndim))
            do i = 1, ndim
                if (active(i).eq.0) then
                    cycle
                endif
                reduced(i, 1:ndim) = 0.d0
                reduced(1:ndim, i) = 0.d0
                reduced(i, i) = 1.d0
                residual(i) = 0.d0
            enddo
            direction = residual
            call rv_gaussj(reduced, ndim, 200, direction, 1, 1)
            if (rv_status.ne.0) then
                return
            endif
            alpha = 1.d0
            hit = 0
            do i = 1, ndim
                if (active(i).ne.0 .or. direction(i).eq.0.d0) then
                    cycle
                endif
                if (direction(i) > 0.d0) then
                    fraction = (high(i) - solution(i)) / direction(i)
                else
                    fraction = (low(i) - solution(i)) / direction(i)
                endif
                if (fraction >= alpha) then
                    cycle
                endif
                alpha = max(0.d0, fraction)
                hit = i
            enddo
            solution(1:ndim) = max(low(1:ndim), &
                min(high(1:ndim), solution(1:ndim) + alpha * direction(1:ndim)))
            if (hit.ne.0) then
                active(hit) = merge(1, -1, direction(hit) > 0.d0)
                cycle
            endif
            residual(1:ndim) = target(1:ndim) - matmul(matrix(1:ndim, 1:ndim), solution(1:ndim))
            worst = 1.d-10
            release = 0
            do i = 1, ndim
                if (active(i).eq.0) then
                    cycle
                endif
                violation = -active(i) * residual(i) / sqrt(max(abs(matrix(i, i)), 1.d-30))
                if (violation <= worst) then
                    cycle
                endif
                worst = violation
                release = i
            enddo
            if (release.eq.0) then
                rhs(1:ndim) = solution(1:ndim)
                success = .true.
                return
            endif
            active(release) = 0
        enddo
    end subroutine rv_bounded_lm_step
end module rv_optimizer_state

!cc   By Trifon Trifonov trifon@hku.hk
!cc   You can modify if as you want, but please
!cc   do not distribute without permision. 
!cc   This is not a final version!!! 
!cc   The final version will be available in the Python RVMod lib
!cc   Trifonov et al. (in prep).

! Fits retain their existing result tuple; callers inspect this status after a call.
! Like DSBLK, this state is not reentrant.
subroutine rv_get_status(ierr)
    implicit none
    integer, intent(out) :: ierr
    integer :: rv_status
    common /RVERROR/ rv_status
    ierr = rv_status
end subroutine rv_get_status

subroutine rv_capacity_check(ndset, npl, ndata, nt, writeflag_fit)
    implicit none
    integer, intent(in) :: ndset, npl, ndata, nt, writeflag_fit
    integer :: rv_status
    integer, parameter :: max_datasets = 20, max_bodies = 10, max_parameters = 200
    common /RVERROR/ rv_status
    rv_status = 0
    if (ndset<1 .or. ndset>max_datasets) then
        rv_status = 1
    elseif (npl<0 .or. npl>=max_bodies) then
        rv_status = 2
    elseif (ndata<1) then
        rv_status = 3
    elseif (nt<0 .or. (writeflag_fit>0 .and. nt<2)) then
        rv_status = 4
    elseif (7*npl + 2*ndset + 2>max_parameters) then
        rv_status = 6
    endif
end subroutine rv_capacity_check

subroutine kepfit_amoeba(epsil, deltat, amoebastarts, &
        when_to_kill, nt, &
        model_max, model_min, gr_flag_in, &
        st_mass, writeflag_best_par, writeflag_RV, &
        writeflag_fit, &
        ndset_in, ndata, data_array, files_param, &
        npl_in, array_npl, &
        final_params, &
        res_array, fit_return, &
        bestpar_1, bestpar_2, bestpar_3, bestpar_4, &
        fit_array, dynamical_planets, coplar_inc, optimizer_options, parameter_bounds, prior_options, angular_prior_options)
    use rv_optimizer_state
    implicit none
    real(8), optional, intent(in) :: optimizer_options(9)
    real(8), optional, intent(in) :: parameter_bounds(200,2), prior_options(200,6)
    real(8), optional, intent(in) :: angular_prior_options(200,3)
    integer :: rv_status
    common /RVERROR/ rv_status


    integer, intent(in) :: epsil, deltat, amoebastarts,npl_in
    integer, intent(in) :: writeflag_best_par, writeflag_RV
    integer, intent(in) :: writeflag_fit, gr_flag_in, ndset_in
    integer, intent(in) :: coplar_inc, ndata, nt
       
    real(4), intent(in) :: when_to_kill, model_max, model_min    

    real(8), intent(in) :: st_mass

    integer :: hkl, gr_flag, jit_flag
 
       
    integer :: npl, ndset, idset,  ma, mfit, i, j, NDSMAX, NPLMAX, MMAX      
    parameter (NDSMAX = 20, NPLMAX = 10, MMAX = 200)
    
    integer :: ii, iter, idsmax(NDSMAX), ia(MMAX) 
    
    integer, allocatable, dimension(:) :: ts
    real(8), allocatable, dimension(:) :: x, y, sig, y_in, ymod
    real(8), allocatable, dimension(:,:) :: ymod_pl,ymod_pl2
    
        
!    real(8) :: y(20000), sig(20000), y_in(20000)
    real(8) :: a(MMAX), covar(MMAX, MMAX)
    real(8) :: rms, mass(NPLMAX), ap(NPLMAX)
    real(8) :: j_mass(NPLMAX), chisq
    real(8) :: x0, incl(NPLMAX), cap0m(NPLMAX)
    real(8) :: plot_start, dt, t_max, loglik, dy, sig2i
    real(8) :: epoch, ftol, jitt(NDSMAX)
    real(8) :: dyda(MMAX), p(MMAX + 1, MMAX), yamoeba(MMAX + 1)
!    real(8) :: ymod_pl(npl_in,ndata),ymod_pl2(npl_in,nt) 
    real(8) :: loglikk, ologlikk, dloglikk, best_w, best_we

!    character(80) version_input, version
    real(8) :: wdot(NPLMAX), u_wdot(NPLMAX)

    real(4) :: t_stop, t_init
    real(8) :: PI, twopi, fixed_jitt    
      
    integer, intent(in) :: dynamical_planets(npl_in)
    
    real(8), intent(in) :: data_array(ndata, 4)
    real(8), intent(in) :: files_param(ndset_in, 4)
    real(8), intent(in) :: array_npl(npl_in, 17, 2)
    real(8), intent(in) :: final_params(7)
    real(8), intent(out) :: res_array(ndata, 6+npl_in)
    real(8), intent(out) :: fit_return(4), fit_array(nt, 2+npl_in)
    real(8), intent(out) :: bestpar_1(npl_in, 17, 2), bestpar_2(ndset_in, 2)
    real(8), intent(out) :: bestpar_3(ndset_in, 2), bestpar_4(9 + 2 * npl_in)
    character(80) :: version
    character(20) :: mode
    

    external rvkep_kepamo, compute_abs_loglik_kep
    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag
    
    call configure_optimizer(optimizer_options)
    rv_stellar_mass = st_mass
    call set_optimizer_deadline(when_to_kill)
    if(amoebastarts==0) opt_active=.false.
    call rv_capacity_check(ndset_in, npl_in, ndata, nt, writeflag_fit)
    if (rv_status.ne.0) return
    allocate(x(max(ndata,nt)), y(ndata), sig(ndata), y_in(ndata), &
            ts(ndata), ymod(max(ndata,nt)))
!    allocate( t_stop,t_init)
    allocate(ymod_pl(npl_in,ndata), ymod_pl2(npl_in,nt))
 
!f2py intent(in) ndset_in, npl_in, ndata
!f2py intent(in) dynamical_planets
!f2py intent(out) res_array, fit_return, fit_array
!f2py intent(out) bestpar_1, bestpar_2, bestpar_3, bestpar_4
!f2py depend(ndset_in) files_array,files_param
!f2py depend(npl_in) array_npl, dynamical_planets
!f2py depend(ndata) data_array
!f2py depend(dt) fit_array

    
        
    t_stop = 0
    t_init = 0
    gr_flag = gr_flag_in
    ndset = ndset_in
    npl = npl_in
    mode = "amoeba"
 
    rms = 0
    covar(:, :) = 0
!    dynamical_planets(:) = 0
!    coplar_inc = 0


    version = "1.05"

!    CALL getarg(1, version_input)
!    if(version_input=='-version') then
!        write(*, *) version
!        return
!    endif

    PI = 3.14159265358979d0
    twopi = 2.d0 * PI
    ftol = 0.000001d0
    if(rvopt(3)>0.d0) ftol=rvopt(3)
 

    call io_read_data(ndata, x, ts, y, sig, jitt, epoch, &
            x0, t_max, a, ia, ma, mfit, incl, cap0m, wdot, u_wdot, hkl, mode, &
            data_array, files_param, &
            array_npl, &
            final_params, coplar_inc,jit_flag)
    if (rv_status.ne.0) return
    call configure_rv_priors(parameter_bounds, prior_options, angular_prior_options, &
            a, ia, ma, npl, ndset, hkl, mode)
    if (rv_status.ne.0) return
    
    
    i = 0
    dloglikk = 10.d0
    loglikk = 0.d0
!    t_init = time()
    
    call cpu_time(t_init)    
    
    do while (dabs(dloglikk)>=rvopt(9))
        if (mfit.eq.0 .or. i.eq.amoebastarts .or. budget_reached()) then
            i = 0
            exit
        endif

        i = i + 1
        ologlikk = loglikk

        call prepare_for_amoeba_kep(p, MMAX + 1, MMAX, yamoeba, a, ia, ma, &
                mfit, compute_abs_loglik_kep, ndata, x, y, dyda, &
                ts, sig, hkl,jit_flag)
        call amoeba_kep(p, yamoeba, MMAX + 1, MMAX, mfit, ftol, &
                compute_abs_loglik_kep, &
                iter, ndata, x, y, dyda, ma, ts, sig, a, ia, &
                loglikk, hkl,jit_flag)

        call cpu_time(t_stop)    
!        t_stop = time() - t_init

!        write(*,*) t_stop-t_init

        
!        CALL SECOND(t_stop)
!        if (t_stop.ge.when_to_kill) then
!           write(*,*) 'Max. time=',when_to_kill, 'sec ', &
!             'exceeded elapsed CPU time =', t_stop-t_init, 'sec ' 
!           exit
!        endif         
        

        loglikk = yamoeba(1)
        dloglikk = ologlikk - loglikk

        j = 0
        do ii = 1, ma
            if (ia(ii).ne.0) then
                j = j + 1
                a(ii) = p(1, j)
            endif
        enddo

        if (when_to_kill.gt.0.0 .and. (t_stop-t_init)>=when_to_kill) then
            write(*, *) 'Max. time=', when_to_kill, 'sec ', &
                    'exceeded elapsed CPU time =', t_stop-t_init, 'sec '
            exit
        endif
    enddo

    opt_active=.false.
    call rv_canonicalize_signed(a, ma)
    if (amoebastarts.gt.0 .and. mfit.gt.0) then
        opt_covariance_active = .true.
        call simplex_covariance(0, ndata, x, y, sig, ts, a, ia, ma, mfit, &
                hkl, jit_flag, dble(epsil), dble(deltat), npl, &
                dynamical_planets, coplar_inc, covar)
        opt_covariance_active = .false.
    endif

    idset = 1
    chisq = 0.d0
    loglik = 0.d0

    if (.not.rv_constraints_active) then
        if (hkl.eq.0) then
            do i = 1, npl
                j = 6 * (i - 1)

                if (a(j + 2)<0.d0) then  !if P<0, set P>0
                    a(j + 2) = abs(a(j + 2))
                endif

                if (a(j + 1)<0.d0) then  !if K<0, set K>0 and w = w+PI
                    a(j + 4) = a(j + 4) + PI
                    a(j + 1) = abs(a(j + 1))
                    if (a(j + 4)>2.d0 * PI) a(j + 4) = a(j + 4) - 2.d0 * PI
                endif
                if (a(j + 3)<0.d0) then  !if e<0, set e>0 and w=w+PI, M0=M0-PI
                    a(j + 3) = abs(a(j + 3))
                    a(j + 4) = a(j + 4) + PI
                    if (a(j + 4)>2.d0 * PI) a(j + 4) = a(j + 4) - 2.d0 * PI
                    a(j + 5) = a(j + 5) - PI
                    if (a(j + 5)<0.d0) a(j + 5) = a(j + 5) + 2.d0 * PI
                endif
                if (a(j + 4)<0.d0) a(j + 4) = dmod(a(j + 4) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 5)<0.d0) a(j + 5) = dmod(a(j + 5) + 2.d0 * PI, 2.d0 * PI)
                !if (a(j+6)<0.d0) a(j+6) = dmod(a(j+6)+2.d0*PI, 2.d0*PI)

                if (a(j + 4)>2.d0 * PI) a(j + 4) = dmod(a(j + 4), 2.d0 * PI)
                if (a(j + 5)>2.d0 * PI) a(j + 5) = dmod(a(j + 5), 2.d0 * PI)
                !if (a(j+6)>2.d0*PI) a(j+6) = dmod(a(j+6), 2.d0*PI )
            enddo
        else
    !        write(*,*) "TEST", hkl
            do i = 1, npl
                j = 6 * (i - 1)
                if (a(j + 1)<0.d0) then  !if K<0, set K>0 and w = w+PI
                    a(j + 4) = -1.d0 * a(j + 4) !which is h = -h, k = -k
                    a(j + 3) = -1.d0 * a(j + 3)
                    a(j + 5) = a(j + 5) + PI
                    a(j + 1) = abs(a(j + 1))
                endif

                if (a(j + 5)<0.d0) a(j + 5) = dmod(a(j + 5) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 5)>2.d0 * PI) a(j + 5) = dmod(a(j + 5), 2.d0 * PI)
                !if (a(j + 6)<0.d0) a(j + 6) = dmod(a(j + 6) + 2.d0 * PI, 2.d0 * PI)
                !if (a(j + 6)>2.d0 * PI) a(j + 6) = dmod(a(j + 6), 2.d0 * PI)
            enddo
        endif
     
    endif

    if (jit_flag.ne.0) then  
        fixed_jitt = a(6 * npl + ndset + 1)
        do i = 2, ndset
            a(6 * npl + ndset + i) = fixed_jitt
        enddo
    endif 
 
 
    do i = 1, ndata
        idset = ts(i)
 
        call RVKEP_kepamo (x(i), a, ymod(i), ymod_pl(:,i), dyda, ma, idset, hkl)
!        write(*,*), ymod(i), ymod_pl(:,i), hkl
        y_in(i) = y(i) - a(6 * npl + idset) - a(6 * npl + 2 * ndset + 1) * x(i) - &
                a(6 * npl + 2 * ndset + 2) * x(i)**2
        ymod(i) = ymod(i) - a(6 * npl + idset)&
                - a(6 * npl + 2 * ndset + 1) * x(i) - &
                a(6 * npl + 2 * ndset + 2) * x(i)**2

        dy = y_in(i) - ymod(i)

        if (writeflag_RV>0) then

            res_array(i, :) = (/ x0 + x(i), &
                    y_in(i) + a(6 * npl + 2 * ndset + 1) * x(i) + &
                            a(6 * npl + 2 * ndset + 2) * x(i)**2, &
                     sig(i),  dble(idset) , dy, ymod(i), &
                            (ymod_pl(j,i), j=1,npl)/)                              
                            
        endif

        sig2i = 1.d0 / (sig(i)**2 + a(6 * npl + ndset + idset)**2)
        chisq = chisq + dy * dy * sig2i
        loglik = loglik - 0.5 * dy * dy * sig2i - &
                0.5 * dlog(twopi * (sig(i)**2&
                        + a(6 * npl + ndset + idset)**2))
        rms = rms + dy**2
    enddo

    rms = dsqrt(rms / dble(ndata))
    call rv_publish_prior(a, rv_prior_flags, ma, loglik, covar)
    fit_return = (/ loglik, rv_reduced_chi2(chisq, ndata, mfit), chisq, rms /)

    call MA_J_kepamo (a, ma, npl, st_mass, mass, ap, hkl, gr_flag)

    if (writeflag_best_par>0) then
        do j = 1, npl + 1
            j_mass(j) = mass(j) / 1.26686534d17
        enddo

        do j = 1, npl
            i = 6 * (j - 1)

            if (hkl.eq.0) then
                best_w = a(i + 4) * 180.d0 / PI
                best_we = dsqrt(covar(i + 4, i + 4)) * 180.d0 / PI
            else
                best_w = a(i + 4)
                best_we = dsqrt(covar(i + 4, i + 4))
            endif

            bestpar_1(j, :, 1) = (/ a(i + 1), a(i + 2), a(i + 3), best_w, &
                    a(i + 5) * 180.d0 / PI, incl(j), cap0m(j), a(i + 6) * 180.d0 / PI, &
                    0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0 /)
            bestpar_1(j, :, 2) = (/ dsqrt(covar(i + 1, i + 1)), &
                    dsqrt(covar(i + 2, i + 2)), dsqrt(covar(i + 3, i + 3)), &
                    best_we, &
                    dsqrt(covar(i + 5, i + 5)) * 180.d0 / PI, 0.d0, 0.d0, &
                    dsqrt(covar(i + 6, i + 6)) * 180.d0 / PI, &
                    0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0 /)
        enddo

        do j = 1, ndset
            i = 6 * npl + j
            bestpar_2(j, :) = (/ a(i), dsqrt(covar(i, i)) /)

            bestpar_3(j, :) = (/ a(6 * npl + ndset + j), &
                    dsqrt(covar(6 * npl + ndset + j, 6 * npl + ndset + j)) /)
            
        enddo

        bestpar_4 = (/ a(6 * npl + 2 * ndset + 1), &
                dsqrt(covar(6 * npl + 2 * ndset + 1, 6 * npl + 2 * ndset + 1)), &
                a(6 * npl + 2 * ndset + 2), &
                dsqrt(covar(6 * npl + 2 * ndset + 2, 6 * npl + 2 * ndset + 2)), &
                dble(ndata), dble(mfit), rms, &
                rv_reduced_chi2(chisq, ndata, mfit), x0, (j_mass(i + 1), i = 1, npl), &
                (ap(i) / 1.49597892d11, i = 1, npl) /)
    endif

    if (writeflag_best_par>0) then
        call rv_bound_results(bestpar_1, bestpar_2, bestpar_3, bestpar_4, npl, ndset, mode)
    endif

    if(writeflag_fit>0) then
        ! Dense plots follow the observations, independently of orbital epoch.
        plot_start = minval(x(1:ndata)) - model_min
        dt = (maxval(x(1:ndata)) + model_max - plot_start) / dble(nt - 1)
        do i = 1, nt
            x(i) = plot_start + (i - 1) * dt
            do j = 1, ndset
                a(6 * npl + j) = 0.0
            enddo
            call RVKEP_kepamo (x(i), a, ymod(i), ymod_pl2(:,i), dyda, ma, 1, hkl)
            !write(*,*) npl
            fit_array(i, :) = (/ x0 + x(i), ymod(i), (ymod_pl2(j,i),j=1,npl) /)
        enddo
    endif
end

!            call RVKEP_keplm (x(i), a, ymod(i), ymod_pl(:,i), dyda, ma, 1, hkl)
!            write(*,*)(ymod_pl(j,i),j=1,npl) 
!            fit_array(i, :) = (/ x0 + x(i), ymod(i), (ymod_pl(j,i),j=1,npl) /)




subroutine kepfit_lm(epsil, deltat, amoebastarts, &
        when_to_kill, nt, &
        model_max, model_min, gr_flag_in, &
        st_mass, writeflag_best_par, writeflag_RV, &
        writeflag_fit, &
        ndset_in, &
        ndata, data_array, files_param, &
        npl_in, array_npl, &
        final_params, &
        res_array, fit_return, &
        bestpar_1, bestpar_2, bestpar_3, bestpar_4, &
        fit_array, dynamical_planets, coplar_inc, optimizer_options, parameter_bounds, prior_options, angular_prior_options)
    use rv_optimizer_state
    implicit none
    real(8), optional, intent(in) :: optimizer_options(9)
    real(8), optional, intent(in) :: parameter_bounds(200,2), prior_options(200,6)
    real(8), optional, intent(in) :: angular_prior_options(200,3)
    real(8) :: opt_ftol, a_before(200)
    integer :: opt_maxiter
    integer :: rv_status
    common /RVERROR/ rv_status
 


    integer, intent(in) :: epsil, deltat, amoebastarts,npl_in
    integer, intent(in) :: writeflag_best_par, writeflag_RV
    integer, intent(in) :: writeflag_fit, gr_flag_in, ndset_in
    integer, intent(in) :: coplar_inc, ndata, nt 
       
    real(4), intent(in) :: when_to_kill, model_max, model_min    

    real(8), intent(in) :: st_mass

    integer :: hkl, gr_flag, jit_flag
 
       
    integer :: npl, ndset, idset,  ma, mfit, i, j, NDSMAX, NPLMAX, MMAX      
    parameter (NDSMAX = 20, NPLMAX = 10, MMAX = 200)
    
    integer :: idsmax(NDSMAX), ia(MMAX) 
    
    integer, allocatable, dimension(:) :: ts
    real(8), allocatable, dimension(:) :: x, y, sig, y_in, ymod

    real(8), allocatable, dimension(:,:) :: ymod_pl,ymod_pl2
     

    real(8) :: a(MMAX), covar(MMAX, MMAX), alpha(MMAX, MMAX)
    real(8) :: rms, mass(NPLMAX), ap(NPLMAX)
    real(8) :: j_mass(NPLMAX), chisq
    real(8) :: x0, incl(NPLMAX), cap0m(NPLMAX)
    real(8) :: plot_start, dt, t_max, loglik, dy
    real(8) :: epoch, jitt(NDSMAX)
    real(8) :: dyda(MMAX)
    real(8) ::  best_w, best_we

!    character(80) version_input, version
    real(8) :: wdot(NPLMAX), u_wdot(NPLMAX)

    real(4) :: t_stop, t_init
    real(8) :: PI, twopi, sig2i, alamda, ochisq, dchisq      
      
    integer, intent(in) :: dynamical_planets(npl_in)
    
    real(8), intent(in) :: data_array(ndata, 4)
    real(8), intent(in) :: files_param(ndset_in, 4)
    real(8), intent(in) :: array_npl(npl_in, 17, 2)
    real(8), intent(in) :: final_params(7)
    real(8), intent(out) :: res_array(ndata, 6+npl_in)
    real(8), intent(out) :: fit_return(4), fit_array(nt, 2+npl_in)
    real(8), intent(out) :: bestpar_1(npl_in, 17, 2), bestpar_2(ndset_in, 2)
    real(8), intent(out) :: bestpar_3(ndset_in, 2), bestpar_4(9 + 2 * npl_in)
    character(80) :: version
    character(20) :: mode  

    external rvkep_keplm

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag
    
    call configure_optimizer(optimizer_options)
    rv_stellar_mass = st_mass
    call set_optimizer_deadline(when_to_kill)
    if(amoebastarts==0) opt_active=.false.
    opt_maxiter=200
    if(rvopt(1)>0.d0) opt_maxiter=int(rvopt(1))
    opt_ftol=1.d-2
    if(rvopt(3)>0.d0) opt_ftol=rvopt(3)
    call rv_capacity_check(ndset_in, npl_in, ndata, nt, writeflag_fit)
    if (rv_status.ne.0) return
    allocate(x(max(ndata,nt)), y(ndata), sig(ndata), y_in(ndata), &
            ts(ndata), ymod(max(ndata,nt)))
    allocate(ymod_pl(npl_in,ndata), ymod_pl2(npl_in,nt))
 
 

!f2py intent(in) ndset_in, npl_in, ndata
!f2py intent(in) dynamical_planets
!f2py intent(out) res_array, fit_return, fit_array
!f2py intent(out) bestpar_1, bestpar_2, bestpar_3, bestpar_4
!f2py depend(ndset_in) files_array,files_param
!f2py depend(npl_in) array_npl, dynamical_planets
!f2py depend(ndata) data_array
!f2py depend(dt) fit_array




    PI = 3.14159265358979d0
    twopi = 2.d0 * PI
        
    gr_flag = gr_flag_in
    ndset = ndset_in
    npl = npl_in
    mode = "lm"
!    epsil = 0
!    deltat = 0
!    dynamical_planets(:) = 0
!    coplar_inc = 0

    version = "1.05"

!    CALL getarg(1, version_input)
!    if(version_input=='-version') then
!        write(*, *) version
!        return
!    endif

    loglik = 0.d0

    call io_read_data(ndata, x, ts, y, sig, jitt, epoch, &
            x0, t_max, a, ia, ma, mfit, incl, cap0m, wdot, u_wdot, hkl, mode, &
            data_array, files_param, &
            array_npl, &
            final_params, coplar_inc,jit_flag)
    if (rv_status.ne.0) return
    call configure_rv_priors(parameter_bounds, prior_options, angular_prior_options, &
            a, ia, ma, npl, ndset, hkl, mode)
    if (rv_status.ne.0) return
    ! Hack to make it compatible with the loglik code
    if (amoebastarts.eq.0) then
        alamda = -1.d0
        call MRQMIN_dynamo (x, y, sig, ndata, a, ia, ma, ts, covar, alpha, MMAX, &
                chisq, rvkep_keplm, alamda, loglik, jitt, hkl)
        if (rv_status.ne.0) return
    else
        alamda = -1.d0
        call MRQMIN_dynamo (x, y, sig, ndata, a, ia, ma, ts, covar, alpha, MMAX, &
                chisq, rvkep_keplm, alamda, loglik, jitt, hkl)
        if (rv_status.ne.0) return

        i = 0
        dchisq = 10.d0
        ochisq = chisq
!        t_init = time()
        
        call cpu_time(t_init)            
        do while ((chisq>=ochisq).or.(dchisq<-opt_ftol))
            if(budget_reached()) exit
            a_before=a
            i = i + 1
!            write(*,*) alamda
            ochisq = chisq
            call MRQMIN_dynamo (x, y, sig, ndata, a, ia, ma, ts, covar, alpha, MMAX, &
                    chisq, rvkep_keplm, alamda, loglik, jitt, hkl)
        if (rv_status.ne.0) return

            dchisq = chisq - ochisq
        if(rvopt(4)>0.d0 .and. chisq<ochisq) then
            if(maxval(abs(a-a_before)/max(1.d0,abs(a_before)))<rvopt(4)) exit
        endif
!            if (i.eq.10) then
!                i = 0
!            endif
            if ((i>=opt_maxiter).or.(alamda>=1d6)) then
                i = 0
                exit
            endif


!            t_stop = time() - t_init
            call cpu_time(t_stop)     
            if (when_to_kill.gt.0.0 .and. (t_stop-t_init)>=when_to_kill) then
                write(*, *) 'Max. time=', when_to_kill, 'sec ', &
                        'exceeded elapsed CPU time =', t_stop-t_init, 'sec '
                exit
            endif
        enddo
    endif

    opt_active=.false.
    call rv_canonicalize_signed(a, ma)
    alamda = 0.d0
    if (amoebastarts.gt.0 .and. .not.deadline_reached()) then
        call MRQMIN_dynamo (x, y, sig, ndata, a, ia, ma, ts, covar, alpha, MMAX, &
                chisq, rvkep_keplm, alamda, loglik, jitt, hkl)
        if (rv_status.ne.0) return
    elseif (amoebastarts.gt.0) then
        call unavailable_covariance(covar, ia, ma)
    endif

    idset = 1
    rms = 0.d0
    chisq = 0.d0
    loglik = 0.d0

    do i = 1, ndata
        idset = ts(i)
        call RVKEP_keplm (x(i), a, ymod(i), ymod_pl(:,i), dyda, ma, ts(i), hkl)
!        xmax = x0 + x(i)

        y_in(i) = y(i) - a(6 * npl + idset)&
                - a(6 * npl + ndset + 1) * x(i)&
                - a(6 * npl + ndset + 2) * x(i)**2

        ymod(i) = ymod(i) - a(6 * npl + idset)&
                - a(6 * npl + ndset + 1) * x(i)&
                - a(6 * npl + ndset + 2) * x(i)**2

        dy = y_in(i) - ymod(i)
        rms = rms + dy**2
        sig2i = 1.d0/(sig(i)**2+jitt(idset)**2)
        chisq = chisq+dy**2*sig2i
        loglik = loglik-0.5d0*(dy**2*sig2i+log(twopi/sig2i))
        if (writeflag_RV>0) then

                                                       
            res_array(i, :) = (/ x0 + x(i),  &
                    y_in(i) + a(6 * npl + ndset + 1) * x(i) + &
                            a(6 * npl + ndset + 2) * x(i)**2, &
                     sig(i),  dble(idset), dy ,ymod(i),  &
                            (ymod_pl(j,i), j=1,npl)/)                                
        endif
    enddo

    rms = dsqrt(rms / dble(ndata))
    call rv_publish_prior(a, rv_prior_flags, ma, loglik, covar)
    fit_return = (/ loglik, rv_reduced_chi2(chisq, ndata, mfit), chisq, rms /)

    call MA_J_keplm (a, ma, npl, st_mass, mass, ap, hkl, gr_flag)

    if (writeflag_best_par>0) then
        do j = 1, npl + 1
            j_mass(j) = mass(j) / 1.26686534d17
        enddo

        do j = 1, npl
            i = 6 * (j - 1)

            if (hkl.eq.0) then
                best_w = a(i + 4) * 180.d0 / PI
                best_we = dsqrt(covar(i + 4, i + 4)) * 180.d0 / PI
            else
                best_w = a(i + 4)
                best_we = dsqrt(covar(i + 4, i + 4))
            endif

            bestpar_1(j, :, 1) = (/ a(i + 1), a(i + 2), a(i + 3), best_w, &
                    a(i + 5) * 180.d0 / PI, incl(j), cap0m(j), a(i + 6) * 180.d0 / PI, &
                    0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0 /)
            bestpar_1(j, :, 2) = (/ dsqrt(covar(i + 1, i + 1)), &
                    dsqrt(covar(i + 2, i + 2)), dsqrt(covar(i + 3, i + 3)), &
                    best_we, &
                    dsqrt(covar(i + 5, i + 5)) * 180.d0 / PI, 0.d0, 0.d0, &
                    dsqrt(covar(i + 6, i + 6)) * 180.d0 / PI, &
                    0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0 /)
        enddo

        do j = 1, ndset
            i = 6 * npl + j
            bestpar_2(j, :) = (/ a(i), dsqrt(covar(i, i)) /)

            bestpar_3(j, :) = (/ jitt(j), 0.d0 /)
        enddo

        bestpar_4 = (/ a(6 * npl + ndset + 1), &
                dsqrt(covar(6 * npl + ndset + 1, 6 * npl + ndset + 1)), &
                a(6 * npl + ndset + 2), &
                dsqrt(covar(6 * npl + ndset + 2, 6 * npl + ndset + 2)), &
                dble(ndata), dble(mfit), rms, &
                rv_reduced_chi2(chisq, ndata, mfit), x0, (j_mass(i + 1), i = 1, npl), &
                (ap(i) / 1.49597892d11, i = 1, npl) /)
    endif

    if (writeflag_best_par>0) then
        call rv_bound_results(bestpar_1, bestpar_2, bestpar_3, bestpar_4, npl, ndset, mode)
    endif

    if(writeflag_fit>0) then
        ! Dense plots follow the observations, independently of orbital epoch.
        plot_start = minval(x(1:ndata)) - model_min
        dt = (maxval(x(1:ndata)) + model_max - plot_start) / dble(nt - 1)
        do i = 1, nt
            x(i) = plot_start + (i - 1) * dt

            do j = 1, ndset
                a(6 * npl + j) = 0.0
            enddo

            call RVKEP_keplm (x(i), a, ymod(i), ymod_pl2(:,i), dyda, ma, 1, hkl)
!            write(*,*)(ymod_pl2(j,i),j=1,npl)
            fit_array(i, :) = (/ x0 + x(i), ymod(i), (ymod_pl2(j,i),j=1,npl) /)
        enddo
    endif
end

 



subroutine dynfit_amoeba(epsil, deltat, amoebastarts, &
        when_to_kill, nt, &
        model_max, model_min, gr_flag_in, &
        st_mass, writeflag_best_par, writeflag_RV, &
        writeflag_fit, &
        ndset_in, &
        ndata, data_array, files_param, &
        npl_in, array_npl, &
        final_params, &
        res_array, fit_return, &
        bestpar_1, bestpar_2, bestpar_3, bestpar_4, &
        fit_array, dynamical_planets, coplar_inc, optimizer_options, parameter_bounds, prior_options, angular_prior_options)
    use rv_optimizer_state
    implicit none
    real(8), optional, intent(in) :: optimizer_options(9)
    real(8), optional, intent(in) :: parameter_bounds(200,2), prior_options(200,6)
    real(8), optional, intent(in) :: angular_prior_options(200,3)
    integer :: rv_status
    common /RVERROR/ rv_status
    

    integer, intent(in) :: amoebastarts,npl_in
    integer, intent(in) :: writeflag_best_par, writeflag_RV
    integer, intent(in) :: writeflag_fit, gr_flag_in, ndset_in
    integer, intent(in) :: coplar_inc, ndata, nt 
       
    real(4), intent(in) :: when_to_kill, model_max, model_min    

    real(8), intent(in) :: st_mass, epsil, deltat

    integer :: hkl, gr_flag, jit_flag
 
       
    integer :: npl, ndset, idset,  ma, mfit, i, j, NDSMAX, NPLMAX, MMAX      
    parameter (NDSMAX = 20, NPLMAX = 10, MMAX = 200)
    
    integer :: ii, iter, idsmax(NDSMAX), ia(MMAX),ts(ndata)
    
!    integer, allocatable, dimension(:) :: ts
!    real(8), allocatable, dimension(:) :: x, t, ys, sigs, y_in, ymod
!    real(8), allocatable, dimension(:,:) :: ymod_pl,ymod_pl2

    real(8) :: t(ndata),ys(ndata), sigs(ndata)
!    real(8) ::  x(ndata), y_in(20000), ymod(20000)
    real(8) :: a(MMAX), covar(MMAX, MMAX)
    real(8) :: rms
    real(8) :: chisq
    real(8) :: incl(NPLMAX), cap0m(NPLMAX)
    real(8) :: t_max, loglik
    real(8) :: epoch, ftol, jitt(NDSMAX)
    real(8) :: p(MMAX + 1, MMAX), yamoeba(MMAX + 1)

    real(8) :: loglikk, ologlikk, dloglikk, t0
!    real(8) :: xj(NPLMAX), yj(NPLMAX),  zj(NPLMAX) 
!    real(8) :: vxj(NPLMAX), vyj(NPLMAX), vzj(NPLMAX)
!    real(8) :: rpl(NPLMAX), rhill(NPLMAX) 
    
!    character(80) version_input, version
    real(8) :: wdot(NPLMAX), u_wdot(NPLMAX)

    real(4) :: t_stop, t_init
    real(8) :: PI    
      
    integer, intent(in) :: dynamical_planets(npl_in)
    
    real(8), intent(in) :: data_array(ndata, 4)
    real(8), intent(in) :: files_param(ndset_in, 4)
    real(8), intent(in) :: array_npl(npl_in, 17, 2)
    real(8), intent(in) :: final_params(7)
    real(8), intent(out) :: res_array(ndata, 6+npl_in)
    real(8), intent(out) :: fit_return(4), fit_array(nt, 2+npl_in)
    real(8), intent(out) :: bestpar_1(npl_in, 17, 2), bestpar_2(ndset_in, 2)
    real(8), intent(out) :: bestpar_3(ndset_in, 2), bestpar_4(9 + 2 * npl_in)
    character(80) :: version
    character(20) :: mode
        
 
    real(8) :: mstar, sini(NPLMAX)  
!    character(80) version_input, version

 
    external RVKEP_dynamo, compute_abs_loglik_dyn 
    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag
    common mstar, sini
     
!f2py intent(in) ndset_in, npl_in, ndata
!f2py intent(in) dynamical_planets
!f2py intent(out) res_array, fit_return, fit_array
!f2py intent(out) bestpar_1, bestpar_2, bestpar_3, bestpar_4
!f2py depend(ndset_in) files_array,files_param
!f2py depend(npl_in) array_npl, dynamical_planets
!f2py depend(ndata) data_array


!    allocate(x(ndata),t(ndata),ys(ndata),sigs(ndata))
!    allocate(y_in(20000), ymod(20000))
!    allocate(ymod_pl(npl_in,20000), ymod_pl2(npl_in,20000)) 


    call configure_optimizer(optimizer_options)
    rv_stellar_mass = st_mass
    call set_optimizer_deadline(when_to_kill)
    if(amoebastarts==0) opt_active=.false.
    call rv_capacity_check(ndset_in, npl_in, ndata, nt, writeflag_fit)
    if (rv_status.ne.0) return
    gr_flag = gr_flag_in
    ndset = ndset_in
    npl = npl_in
    mode = "amoeba_dyn"
    mstar = st_mass
    covar(:, :) = 0
    PI = 3.14159265358979d0
    version = "1.05"

!    CALL getarg(1, version_input)
!    if(version_input=='-version') then
!        write(*, *) version
!        return
!    endif

    loglikk = 0
    ftol = 0.001d0
    if(rvopt(3)>0.d0) ftol=rvopt(3)

    call io_read_data (ndata, t, ts, ys, sigs, jitt, &
            epoch, t0, t_max, a, ia, ma, mfit, incl, cap0m, & 
            wdot, u_wdot, hkl, mode, &
            data_array, files_param, &
            array_npl, &
            final_params, coplar_inc,jit_flag)
    if (rv_status.ne.0) return
    call configure_rv_priors(parameter_bounds, prior_options, angular_prior_options, &
            a, ia, ma, npl, ndset, hkl, mode)
    if (rv_status.ne.0) return

    i = 0
    dloglikk = 10.d0
!    t_init = time()
    call cpu_time(t_init)         
  

    
    do while (dabs(dloglikk)>=rvopt(9))
        if (mfit.eq.0 .or. i.eq.amoebastarts .or. budget_reached()) then
            i = 0
            exit
        endif
        i = i + 1
        ologlikk = loglikk

        call prepare_for_amoeba_dyn(p, MMAX + 1, MMAX, yamoeba, a, ia, ma, &
                mfit, compute_abs_loglik_dyn, ndata, t, ys, &
                ts, sigs, epsil, deltat, hkl, & 
                dynamical_planets, coplar_inc, jit_flag)

        call amoeba_dyn(p, yamoeba, MMAX + 1, MMAX, mfit, ftol, &
                compute_abs_loglik_dyn, &
                iter, ndata, t, ys, ma, ts, sigs, a, ia, epsil, deltat, hkl, &
                npl, dynamical_planets, coplar_inc, jit_flag)

!        t_stop = time() - t_init
        call cpu_time(t_stop)     


        loglikk = yamoeba(1)
        dloglikk = ologlikk - loglikk

        j = 0
        do ii = 1, ma
            if (ia(ii).ne.0) then
                j = j + 1
                a(ii) = p(1, j)
            endif
        enddo

        if (when_to_kill.gt.0.0 .and. (t_stop-t_init)>=when_to_kill) then
            write(*, *) 'Max. time=', when_to_kill, 'sec ', &
                    'exceeded elapsed CPU time =', t_stop-t_init, 'sec '
            exit
        endif
 
     
    enddo

 
    j = 0
    loglik = 0.0d0
    chisq = 0.0d0
    rms = 0.0d0
    

    opt_active=.false.
    call rv_canonicalize_signed(a, ma)
    if (amoebastarts.gt.0 .and. mfit.gt.0) then
        opt_covariance_active = .true.
        call simplex_covariance(1, ndata, t, ys, sigs, ts, a, ia, ma, mfit, &
                hkl, jit_flag, epsil, deltat, npl, &
                dynamical_planets, coplar_inc, covar)
        opt_covariance_active = .false.
    endif

    call io_write_bf_ewcop_fin_dynamo(a, covar, t, ys, ndata, ts, &
            ma, mfit, t0, t_max, sigs, chisq, rms, loglik, writeflag_RV, &
            writeflag_best_par, writeflag_fit, epsil, deltat, &
            nt, model_max, model_min, hkl, wdot, u_wdot, &
            dynamical_planets, &
            res_array, fit_return, &
            bestpar_1, bestpar_2, bestpar_3, bestpar_4, &
            fit_array, coplar_inc,jit_flag)

 
return
end

 




subroutine dynfit_lm(epsil, deltat, amoebastarts, &
        when_to_kill, nt, &
        model_max, model_min, gr_flag_in, &
        st_mass, writeflag_best_par, writeflag_RV, &
        writeflag_fit, &
        ndset_in, &
        ndata, data_array, files_param, &
        npl_in, array_npl, &
        final_params, &
        res_array, fit_return, &
        bestpar_1, bestpar_2, bestpar_3, bestpar_4, &
        fit_array, dynamical_planets, coplar_inc, optimizer_options, parameter_bounds, prior_options, angular_prior_options)
    use rv_optimizer_state
    implicit none
    real(8), optional, intent(in) :: optimizer_options(9)
    real(8), optional, intent(in) :: parameter_bounds(200,2), prior_options(200,6)
    real(8), optional, intent(in) :: angular_prior_options(200,3)
    real(8) :: opt_ftol, a_before(200)
    integer :: opt_maxiter
    integer :: rv_status
    common /RVERROR/ rv_status
    


    integer, intent(in) :: amoebastarts,npl_in
    integer, intent(in) :: writeflag_best_par, writeflag_RV
    integer, intent(in) :: writeflag_fit, gr_flag_in, ndset_in
    integer, intent(in) :: coplar_inc, ndata, nt
       
    real(4), intent(in) :: when_to_kill, model_max, model_min    

    real(8), intent(in) :: st_mass, epsil, deltat

    integer :: hkl, gr_flag, jit_flag
 
       
    integer :: npl, ndset, idset,  ma, mfit, i, NDSMAX, NPLMAX, MMAX      
    parameter (NDSMAX = 20, NPLMAX = 10, MMAX = 200)
    
    integer :: idsmax(NDSMAX), ia(MMAX),ts(ndata)
    
!    integer, allocatable, dimension(:) :: ts
!    real(8), allocatable, dimension(:) :: x, t, ys, sigs, y_in, ymod
!    real(8), allocatable, dimension(:,:) :: ymod_pl,ymod_pl2

    real(8) :: t(ndata),ys(ndata), sigs(ndata)
!    real(8) ::  x(ndata), y_in(20000), ymod(20000)
    real(8) :: a(MMAX), covar(MMAX, MMAX)
    real(8) :: rms
    real(8) :: chisq,alamda, ochisq, dchisq
    real(8) :: incl(NPLMAX), cap0m(NPLMAX)
    real(8) :: t_max, loglik
    real(8) :: epoch, jitt(NDSMAX), alpha(MMAX, MMAX)

    real(8) ::  t0
!    real(8) :: xj(NPLMAX), yj(NPLMAX),  zj(NPLMAX) 
!    real(8) :: vxj(NPLMAX), vyj(NPLMAX), vzj(NPLMAX)
!    real(8) :: rpl(NPLMAX), rhill(NPLMAX) 
    
!    character(80) version_input, version
    real(8) :: wdot(NPLMAX), u_wdot(NPLMAX)

    real(4) :: t_stop, t_init
    real(8) :: PI    
      
    integer, intent(in) :: dynamical_planets(npl_in)
    
    real(8), intent(in) :: data_array(ndata, 4)
    real(8), intent(in) :: files_param(ndset_in, 4)
    real(8), intent(in) :: array_npl(npl_in, 17, 2)
    real(8), intent(in) :: final_params(7)
    real(8), intent(out) :: res_array(ndata, 6+npl_in)
    real(8), intent(out) :: fit_return(4), fit_array(nt, 2+npl_in)
    real(8), intent(out) :: bestpar_1(npl_in, 17, 2), bestpar_2(ndset_in, 2)
    real(8), intent(out) :: bestpar_3(ndset_in, 2), bestpar_4(9 + 2 * npl_in)
    character(80) :: version
    character(20) :: mode
        
 
    real(8) :: mstar, sini(NPLMAX)  
!    character(80) version_input, version

    external rvkep_ewcop_fin 
    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag
    common mstar, sini    
 
 
 
!f2py intent(in) ndset_in, npl_in, ndata
!f2py intent(in) dynamical_planets
!f2py intent(out) res_array, fit_return, fit_array
!f2py intent(out) bestpar_1, bestpar_2, bestpar_3, bestpar_4
!f2py depend(ndset_in) files_array,files_param
!f2py depend(npl_in) array_npl, dynamical_planets
!f2py depend(ndata) data_array
!f2py depend(dt) fit_array
 
    call configure_optimizer(optimizer_options)
    rv_stellar_mass = st_mass
    call set_optimizer_deadline(when_to_kill)
    if(amoebastarts==0) opt_active=.false.
    opt_maxiter=200
    if(rvopt(1)>0.d0) opt_maxiter=int(rvopt(1))
    opt_ftol=1.d-5
    if(rvopt(3)>0.d0) opt_ftol=rvopt(3)
    call rv_capacity_check(ndset_in, npl_in, ndata, nt, writeflag_fit)
    if (rv_status.ne.0) return
    PI = 3.14159265358979d0
    gr_flag = gr_flag_in
    ndset = ndset_in
    npl = npl_in
    mode = "lm_dyn"
    mstar = st_mass
    covar(:, :) = 0
!    dynamical_planets(:) = 0

    version = "1.05"

!    CALL getarg(1, version_input)
!    if(version_input=='-version') then
!        write(*, *) version
!        return
!    endif

    loglik = 0.d0
    rms = 0.d0

    call io_read_data (ndata, t, ts, ys, sigs, jitt, &
            epoch, t0, t_max, a, ia, ma, mfit, incl, cap0m, wdot, u_wdot, hkl, mode, &
            data_array, files_param, &
            array_npl, &
            final_params, coplar_inc,jit_flag)
    if (rv_status.ne.0) return
            
            

    ! A Keplerian RV has no dependence on its inclination or node. Exclude
    ! these null columns from LM even when an older session marks them free.
    if (any(dynamical_planets.eq.0)) then
        do i = 1, npl
            if (dynamical_planets(i).eq.0) then
                ia(7*(i-1)+7) = 0
                if (.not.(coplar_inc.ne.0.and.i.eq.1.and.any(dynamical_planets.eq.1))) &
                    ia(7*(i-1)+6) = 0
            endif
            if (coplar_inc.ne.0.and.i.gt.1) ia(7*(i-1)+6) = 0
        enddo
        mfit = count(ia(1:ma).ne.0)
    endif

    call configure_rv_priors(parameter_bounds, prior_options, angular_prior_options, &
            a, ia, ma, npl, ndset, hkl, mode)
    if (rv_status.ne.0) return
    !*****set alamda to be negtive for initializing******
    call cpu_time(t_init)
    alamda = -1.d0
    call MRQMIN_dynlm (t, ts, ys, sigs, ndata, a, ia, ma, covar, alpha, MMAX, &
            chisq, rvkep_ewcop_fin, alamda, loglik, jitt, epsil, deltat, hkl, coplar_inc, &
        dynamical_planets)
        if (rv_status.ne.0) return

    i = 0
    dchisq = 10.d0
    ochisq = chisq
    do while ((chisq>=ochisq).or.(dchisq<-opt_ftol))
        if (amoebastarts.eq.0) exit
        call cpu_time(t_stop)
        if (when_to_kill.gt.0.0.and.(t_stop-t_init)>=when_to_kill) then
            write(*,*) 'Max. time=', when_to_kill, &
                'sec exceeded elapsed CPU time =', t_stop-t_init, 'sec'
            exit
        endif
        if (i.eq.amoebastarts .and. rvopt(1)==0.d0) then
            exit
        endif
        if(budget_reached()) exit
        a_before=a
        i = i + 1
        ochisq = chisq
!        write(*,*) alamda        
        call MRQMIN_dynlm (t, ts, ys, sigs, ndata, a, ia, ma, covar, alpha, &
                MMAX, chisq, rvkep_ewcop_fin, alamda, loglik, jitt, epsil, deltat, hkl, coplar_inc, &
        dynamical_planets)
        if (rv_status.ne.0) return

        dchisq = chisq - ochisq
        if(rvopt(4)>0.d0 .and. chisq<ochisq) then
            if(maxval(abs(a-a_before)/max(1.d0,abs(a_before)))<rvopt(4)) exit
        endif

        if ((i>=opt_maxiter).or.(alamda>=1d6)) then
            i = 0
            exit
        endif

!        t_stop = time() - t_init
        call cpu_time(t_stop)     
        if (when_to_kill.gt.0.0 .and. (t_stop-t_init)>=when_to_kill) then
            write(*, *) 'Max. time=', when_to_kill, 'sec ', &
                    'exceeded elapsed CPU time =', t_stop-t_init, 'sec '
            exit
        endif
    enddo

    !*******final output******************
    opt_active=.false.
    call rv_canonicalize_signed(a, ma)
    alamda = 0.d0

    if (amoebastarts.gt.0 .and. .not.deadline_reached()) then
        call MRQMIN_dynlm (t, ts, ys, sigs, ndata, a, ia, ma, covar, alpha, MMAX, &
                chisq, rvkep_ewcop_fin, alamda, loglik, jitt, epsil, deltat, hkl, coplar_inc, &
                dynamical_planets)
        if (rv_status.ne.0) return
    elseif (amoebastarts.gt.0) then
        call unavailable_covariance(covar, ia, ma)
    endif

    call io_write_bf_ewcop_fin_dynlm (a, covar, t, ys, ndata, ts, &
             ma, mfit, t0, t_max, sigs, chisq, rms, writeflag_RV, &
             writeflag_best_par, writeflag_fit, jitt, epsil, deltat, &
             nt, model_max, model_min, hkl, wdot, u_wdot, &
             res_array, fit_return, &
             bestpar_1, bestpar_2, bestpar_3, bestpar_4, &
             fit_array, coplar_inc,jit_flag, &
        dynamical_planets)
return
end subroutine dynfit_lm

subroutine compute_abs_loglik_kep(ndata, x, y, a2, dyda, ma, mfit, ts, &
        sig, loglik, a, ia, hkl,jit_flag)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use rv_optimizer_state
    implicit none
    real(8) :: penalty, prior_gradient(200), prior_curvature(200)
    logical :: prior_valid

    integer :: MMAX, NDSMAX, npl, ndset, idset, mfit, gr_flag, jit_flag
    parameter (MMAX = 200, NDSMAX = 20)
    real(8) :: loglik, PI, TWOPI, fixed_jitt
    parameter (PI = 3.14159265358979d0)
    parameter (TWOPI = 2.0 * PI)
    integer :: ndata, i, j, ma, ts(ndata), ia(MMAX), idsmax(NDSMAX), hkl
    real(8) :: dy, sig(ndata), dyda(MMAX), x(ndata), y(ndata)
    real(8) :: a(MMAX), a2(mfit), a3(MMAX), sig2i, y_in(ndata),&
            y2(ndata), y2_pl(10,ndata)

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    if(budget_reached()) then
        loglik=huge(1.d0)/100.d0;return
    endif
    if (opt_active .or. opt_covariance_active) opt_evals = opt_evals+1
    loglik = 0.d0
    j = 0
    do i = 1, ma
        if (ia(i).ne.0) then
            j = j + 1
            a3(i) = a2(j)
        else
            a3(i) = a(i)
        endif
               
        
    enddo
 
    if (jit_flag.ne.0) then  
        fixed_jitt = a3(6 * npl + ndset + 1)
        do i = 2, ndset
            a3(6 * npl + ndset + i) = fixed_jitt
        enddo
    endif
  
    call rv_canonicalize_signed(a3, ma)
    call rv_prior_terms(a3, ma, penalty, prior_gradient, prior_curvature, prior_valid)
    if (.not.prior_valid) then
        loglik = huge(1.d0)/100.d0
        return
    endif

    do i = 1, ndata
        idset = ts(i)
        
        call RVKEP_kepamo (x(i), a3, y2(i), y2_pl(:,i), dyda, ma, idset, hkl)
        if (.not.ieee_is_finite(y2(i))) then
            loglik = huge(1.d0)/100.d0
            return
        endif
        y_in(i) = y(i) - a3(6 * npl + idset) - &
                a3(6 * npl + 2 * ndset + 1) * x(i)&
                - a3(6 * npl + 2 * ndset + 2) * x(i)**2

        y2(i) = y2(i) - a3(6 * npl + idset) - &
                a3(6 * npl + 2 * ndset + 1) * x(i)&
                - a3(6 * npl + 2 * ndset + 2) * x(i)**2

        dy = y_in(i) - y2(i)

        sig2i = 1.d0 / (sig(i)**2 + a3(6 * npl + ndset + idset)**2)

        loglik = loglik + 0.5 * dy * dy * sig2i + &
                dlog(dsqrt(TWOPI * (sig(i)**2 + &
                        a3(6 * npl + ndset + idset)**2)))
    enddo
    loglik = loglik - ndata * dlog(dsqrt(TWOPI)) + penalty
    return
end

subroutine compute_abs_loglik_dyn(ndata, x, y, a2, ma, mfit, ts, &
        sig, loglik, a, ia, epsil, deltat, hkl, dynamical_planets, &
        coplar_inc,jit_flag)

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use rv_optimizer_state
    implicit none
    real(8) :: penalty, prior_gradient(200), prior_curvature(200)
    logical :: prior_valid
    integer :: MMAX, npl, ndset, NDSMAX, idset, mfit, hkl, gr_flag,ndata
    parameter (MMAX = 200, NDSMAX = 20)
    real(8) :: twopi, loglik, fixed_jitt
    parameter (twopi = 6.28318530717958d0)
    integer  :: i, j, ma, ts(ndata), ia(MMAX), idsmax(NDSMAX)
    
    real(8) :: dy, sig(ndata), x(ndata), y(ndata), y_pl(npl,ndata)
    real(8) :: a(MMAX), a2(mfit), a3(MMAX), sig2i, y_in(ndata)
    real(8) :: y2(ndata), epsil, deltat
    integer dynamical_planets(npl), coplar_inc,jit_flag

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    j = 0
    do i = 1, ma
        if (ia(i).ne.0) then
            j = j + 1
            a3(i) = a2(j)
        else
            a3(i) = a(i)
        endif
    enddo
     
    if (jit_flag.ne.0) then  
        fixed_jitt = a3(7 * npl + ndset + 1)
        do i = 2, ndset
            a3(7 * npl + ndset + i) = fixed_jitt
        enddo
    endif
    
    if(budget_reached()) then
        loglik=huge(1.d0)/100.d0;return
    endif
    if (opt_active .or. opt_covariance_active) opt_evals = opt_evals+1
    loglik = 0.d0

    call rv_canonicalize_signed(a3, ma)
    call rv_prior_terms(a3, ma, penalty, prior_gradient, prior_curvature, prior_valid)
    if (.not.prior_valid) then
        loglik = huge(1.d0)/100.d0
        return
    endif

    call RVKEP_dynamo (x, a3, y2, y_pl, ma, ndata, epsil, deltat, hkl, &
            dynamical_planets, ts, coplar_inc)
    if (.not.all(ieee_is_finite(y2))) then
        loglik = huge(1.d0)/100.d0
        return
    endif


    do i = 1, ndata
        idset = ts(i)
        y_in(i) = y(i) - a3(7 * npl + idset)&
                - a3(7 * npl + 2 * ndset + 1) * (x(i) / 86400.d0)&
                - a3(7 * npl + 2 * ndset + 2) * (x(i) / 86400.d0)**2

        dy = y_in(i) - y2(i)

        sig2i = 1.d0 / (sig(i)**2 + a3(7 * npl + ndset + idset)**2)

        loglik = loglik + 0.5 * dy * dy * sig2i + &
                dlog(dsqrt(twopi * (sig(i)**2 + &
                        a3(7 * npl + ndset + idset)**2)))
    enddo
    loglik = loglik - ndata * dlog(dsqrt(TWOPI)) + penalty
    return
end

subroutine io_read_data(ndata, t, ts, ys, sigs, jitt, epoch, t0, t_max, &
        ar, iar, ma, mfit, incl, cap0m, wdot, u_wdot, hkl, mode, &
        data_array, files_param, &
        array_npl, &
        final_params, coplar_inc,jit_flag)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer :: rv_status
    common /RVERROR/ rv_status
    integer :: ndset, idset, ndata, NDSMAX, NPLMAX, MMAX, npl, ma
    real(8) :: t(ndata), ys(ndata), sigs(ndata), PI
    parameter (NDSMAX = 20, NPLMAX = 10, MMAX = 200)
    parameter(PI = 3.14159265358979d0)
    real(8) :: ar(MMAX), incl(NPLMAX), cap0m(NPLMAX)
    integer :: iar(MMAX), u_off(NDSMAX), u_jit(NDSMAX), hkl
    integer :: idsmax(NDSMAX), ts(ndata), u_incl, u_cap0m, mfit
    real(8) :: jitt(NDSMAX), t0, t_max, epoch
    real(8) :: off(NDSMAX)
    integer :: i, j, gr_flag
    real(8) :: wdot(NPLMAX), u_wdot(NPLMAX)

    real(8) :: data_array(ndata, 4)
    real(8) :: files_param(ndset, 4)
    real(8) :: array_npl(npl, 17, 2)
    real(8) :: final_params(7)
    character(20) :: mode
    integer :: ndsetmode, arr_pos, coplar_inc, jit_flag

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    call rv_capacity_check(ndset, npl, ndata, 0, 0)
    if (rv_status.ne.0) return
    if (any(.not.ieee_is_finite(data_array(:,4)))) then
        rv_status = 5
        return
    endif
    if (any(data_array(:,4)<1.d0) .or. any(data_array(:,4)>dble(ndset))) then
        rv_status = 5
        return
    endif
    if (any(data_array(:,4)/=anint(data_array(:,4)))) then
        rv_status = 5
        return
    endif
    hkl = int(final_params(6))
    jit_flag = int(final_params(7))
    
    


    off(1:ndset) = files_param(:, 1)
    u_off(1:ndset) = int(files_param(:, 2))
    jitt(1:ndset) = files_param(:, 3)
    if (jit_flag.ne.0) jitt(1:ndset) = jitt(1)
    u_jit(1:ndset) = int(files_param(:, 4))
    t(1:ndata) = data_array(:, 1)
    ys(1:ndata) = data_array(:, 2)
    sigs(1:ndata) = data_array(:, 3)
    ts(1:ndata) = int(data_array(:, 4))
    
!    write(*,*) ts



    ndsetmode = 0
    arr_pos = 0
    if (mode.eq."amoeba") then
        ndsetmode = 2 * ndset
        arr_pos = 6
    elseif (mode.eq."lm") then
        ndsetmode = ndset
        arr_pos = 6
    elseif (mode.eq."amoeba_dyn") then
        ndsetmode = 2 * ndset
        arr_pos = 7
    elseif (mode.eq."lm_dyn") then
        ndsetmode = ndset
        arr_pos = 7
    endif

    do i = 1, ndset
!        i = arr_pos * (j - 1)
        ar(arr_pos * npl + i) = off(i)
        iar(arr_pos * npl + i) = u_off(i)
        
        if (mode.eq."amoeba" .or. mode.eq."amoeba_dyn") then
        
            if (jit_flag.eq.0) then
                ar(arr_pos * npl + ndset + i) = jitt(i)
                iar(arr_pos * npl + ndset + i) = u_jit(i)
            else
                if (i.eq.1)  then
                    ar(arr_pos * npl + ndset + i) = jitt(i)
                    iar(arr_pos * npl + ndset + i) = u_jit(i)
                else
                    ar(arr_pos * npl + ndset + i) = jitt(1)
                    iar(arr_pos * npl + ndset + i) = 0                      
                endif            
            endif       

        endif
    enddo

    ma = arr_pos * npl + ndsetmode + 2


    do j = 1, npl
        i = arr_pos * (j - 1)
        !array_npl order:
        !K P e w Ma incl ome wdot t0 RR aR a m tw h k lamb
        ar(i + 1) = array_npl(j, 1, 1)
        iar(i + 1) = int(array_npl(j, 1, 2))
        ar(i + 2) = array_npl(j, 2, 1)
        iar(i + 2) = int(array_npl(j, 2, 2))
        if (hkl.eq.0) then
            ar(i + 3) = array_npl(j, 3, 1)
            iar(i + 3) = int(array_npl(j, 3, 2))
            ar(i + 4) = array_npl(j, 4, 1)
            iar(i + 4) = int(array_npl(j, 4, 2))
            ar(i + 5) = array_npl(j, 5, 1)
            iar(i + 5) = int(array_npl(j, 5, 2))
        else
            ar(i + 3) = array_npl(j, 15, 1)
            iar(i + 3) = int(array_npl(j, 15, 2))
            ar(i + 4) = array_npl(j, 16, 1)
            iar(i + 4) = int(array_npl(j, 16, 2))
            ar(i + 5) = array_npl(j, 17, 1)
            iar(i + 5) = int(array_npl(j, 17, 2))
        endif

        if (mode.eq."amoeba" .or. mode.eq."lm") then
            incl(j) = array_npl(j, 6, 1)
            u_incl = int(array_npl(j, 6, 2))
            cap0m(j) = array_npl(j, 7, 1)
            u_cap0m = int(array_npl(j, 7, 2))
            ar(i + 6) = array_npl(j, 8, 1)
            iar(i + 6) = int(array_npl(j, 8, 2))
            if (gr_flag.ne.0) iar(i + 6) = 0

            wdot(j) = 0
            u_wdot(j) = 0
        elseif (mode.eq."amoeba_dyn".or.mode.eq."lm_dyn") then
            if (coplar_inc.eq.0) then
                ar(i + 6) = array_npl(j, 6, 1)
                iar(i + 6) = int(array_npl(j, 6, 2))
            else
                if (i.eq.0)  then
                    ar(i + 6) = array_npl(1, 6, 1)
                    iar(i + 6) = int(array_npl(1, 6, 2))
                else
                    ar(i + 6) = array_npl(1, 6, 1)
                    iar(i + 6) = 0    
                endif            
            endif

            ar(i + 7) = array_npl(j, 7, 1)
            iar(i + 7) = int(array_npl(j, 7, 2))
            wdot(j) = array_npl(j, 8, 1)
            u_wdot(j) = int(array_npl(j, 8, 2))

            incl(j) = 0
            u_incl = 0
            cap0m(j) = 0
            u_cap0m = 0

            if (mode.eq."amoeba_dyn".or. mode.eq."lm_dyn") then
                ar(i + 2) = ar(i + 2) * 8.64d4 !second as unit
            endif
        endif
        !inclinations and cap0m are always ignored in the fit, just for consistency with dynamical input and output
    enddo
    !u_jit read for consistency with input/output in loglik case, but here we don't actually save this information and not use it, jitters cannot be used for fit in chi^2 minimization

    ar(arr_pos * npl + ndsetmode + 1) = final_params(1)
    iar(arr_pos * npl + ndsetmode + 1) = int(final_params(2))
    ar(arr_pos * npl + ndsetmode + 2) = final_params(3)
    iar(arr_pos * npl + ndsetmode + 2) = int(final_params(4))

    epoch = final_params(5)
    t_max = t(ndata)

    if (epoch.eq.0) then
        t0 = t(1)
    else
        t0 = epoch
    endif

    do j = 1, npl
        i = arr_pos * (j - 1)
        if (hkl.eq.0) then
            ar(i + 4) = ar(i + 4) * PI / 180.d0
        endif
        ar(i + 5) = ar(i + 5) * PI / 180.d0
        ar(i + 6) = ar(i + 6) * PI / 180.d0
        if (mode.eq."amoeba_dyn".or.mode.eq."lm_dyn") then
            ar(i + 7) = ar(i + 7) * PI / 180.d0
        endif
    enddo

    do i = 1, ndata
        t(i) = (t(i) - t0)             ! time unit is day
        if (mode.eq."amoeba_dyn".or.mode.eq."lm_dyn") then
            t(i) = t(i) * 8.64d4          ! time unit is second
        endif
    enddo

    mfit = 0
    do j = 1, ma
        if (iar(j).ne.0) mfit = mfit + 1
    enddo
    return   
end


 
subroutine RVKEP_kepamo (x, a, y, y_pl, dyda, ma, ts, hkl)
    use rv_optimizer_state, only: rv_stellar_mass
    implicit none
    real(8) :: PI, TWOPI
    parameter (PI = 3.14159265358979d0)
    parameter (TWOPI = 2.0d0 * PI)
    integer :: npl, ndset, idset, ma, i, j, NDSMAX, ts, hkl, gr_flag
    parameter (NDSMAX = 20)
    integer :: idsmax(NDSMAX)
    real(8) :: x, y, a(ma), a2(ma), dyda(ma), mass(10), ap(10),y_pl(10)
    real(8) :: cosw, sinw, capm, cape, cose, sine, cosf, sinf, fac1, fac2, fac3
    real(8) :: orbel_ehybrid, omega(10), capmm(10), ecc(10)
    real(8) :: omegad(10)

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    y = 0.d0

    do i = 1, ma
        a2(i) = a(i)
    enddo

    if (hkl.eq.0) then

        do i = 1, npl
            j = 6 * (i - 1)

            if (a2(j + 2)<0.d0) then  ! if P<0, set P>0
                a2(j + 2) = dabs(a2(j + 2))
            endif

            if (a2(j + 1)<0.d0) then  ! if K<0, set K>0 and w = w+PI
                a2(j + 4) = a2(j + 4) + PI
                a2(j + 1) = dabs(a2(j + 1))
                if (a2(j + 4)>2.d0 * PI) a2(j + 4) = a2(j + 4) - 2.d0 * PI
            endif
            if (a2(j + 3)<0.d0) then  ! if e<0, set e>0 and w=w+PI, M0=M0-PI
                a2(j + 3) = dabs(a2(j + 3))
                a2(j + 4) = a2(j + 4) + PI
                if (a2(j + 4)>2.d0 * PI) a2(j + 4) = a2(j + 4) - 2.d0 * PI
                a2(j + 5) = a2(j + 5) - PI
                if (a2(j + 5)<0.d0) a2(j + 5) = a2(j + 5) + 2.d0 * PI
            endif
            if (a2(j + 4)<0.d0) a2(j + 4) = dmod(a2(j + 4) + 2.d0 * PI, 2.d0 * PI)
            if (a2(j + 5)<0.d0) a2(j + 5) = dmod(a2(j + 5) + 2.d0 * PI, 2.d0 * PI)
            !if (a2(j+6)<0.d0) a2(j+6)=dmod(a2(j+6)+2.d0*PI,2.d0*PI)

            if (a2(j + 4)>2.d0 * PI) a2(j + 4) = dmod(a2(j + 4), 2.d0 * PI)
            if (a2(j + 5)>2.d0 * PI) a2(j + 5) = dmod(a2(j + 5), 2.d0 * PI)
            !if (a2(j+6)>2.d0*PI) a2(j+6)=dmod(a2(j+6), 2.d0*PI)

            ecc(i) = a2(j + 3)
            omega(i) = a2(j + 4)
            capmm(i) = a2(j + 5)

            if(gr_flag.ne.0) call MA_J_kepamo (a2, ma, npl, rv_stellar_mass, &
                    mass, ap, hkl, gr_flag)

            omegad(i) = a2(j + 6)
        enddo
    else
        do i = 1, npl
            j = 6 * (i - 1)
            if (a2(j + 1)<0.d0) then !if K<0, set K>0 and w = w+PI
                a2(j + 4) = -1.d0 * a2(j + 4) !which is h = -h, k = -k
                a2(j + 3) = -1.d0 * a2(j + 3)
                a2(j + 5) = a2(j + 5) + PI
                a2(j + 1) = dabs(a2(j + 1))
            endif

            ecc(i) = dsqrt(a2(j + 3)**2 + a2(j + 4)**2)
            omega(i) = datan2(a2(j + 3), a2(j + 4))

            if(omega(i)<0.d0)omega(i) = dmod(omega(i) + 2.d0 * PI, 2.d0 * PI)
            if(omega(i)>0.d0)omega(i) = dmod(omega(i), 2.d0 * PI)
            if (a2(j + 5)<0.d0) a2(j + 5) = dmod(a2(j + 5) + 2.d0 * PI, 2.d0 * PI)
            if (a2(j + 5)>2.d0 * PI) a2(j + 5) = dmod(a2(j + 5), 2.d0 * PI)

            capmm(i) = a2(j + 5) - omega(i)

            if(capmm(i)<0.d0)capmm(i) = dmod(capmm(i) + 2.d0 * PI, 2.d0 * PI)
            if(capmm(i)>0.d0)capmm(i) = dmod(capmm(i), 2.d0 * PI)

            if(gr_flag.ne.0) call MA_J_kepamo (a2, ma, npl, rv_stellar_mass, &
                    mass, ap, hkl, gr_flag)            
            omegad(i) = a2(j + 6)
        enddo
    endif

    if (hkl.eq.0) then
        do j = 1, npl
            i = 6 * (j - 1)
            cosw = dcos(omega(j) + omegad(j) * x / 365.25d0)
            sinw = dsin(omega(j) + omegad(j) * x / 365.25d0)

            capm = TWOPI * x / a2(2 + i) + capmm(j)
            capm = dmod(capm, 2.d0 * PI)

            cape = ORBEL_EHYBRID (ecc(j), capm)
            cose = dcos(cape)
            sine = dsin(cape)

            cosf = (cose - ecc(j)) / (1.d0 - ecc(j) * cose)
            sinf = (dsqrt(1.d0 - ecc(j)**2) * sine) / (1.d0 - ecc(j) * cose)

            fac1 = cosw * cosf - sinw * sinf + ecc(j) * cosw

            fac2 = (cosw * sinf + sinw * cosf) / (1.d0 - ecc(j) * cose)**2
            fac3 = -a2(1 + i) * dsqrt(1.d0 - ecc(j)**2) * fac2

            y_pl(j) = a2(1 + i) * fac1
            y = y + a2(1 + i) * fac1
            dyda(1 + i) = fac1
            dyda(2 + i) = -TWOPI * fac3 * x / a2(2 + i)**2
            dyda(3 + i) = a2(1 + i) * cosw - a2(1 + i) * sine * (2.d0 - ecc(j)**2 - ecc(j) * cose) * &
                    fac2 / dsqrt(1.d0 - ecc(j)**2)
            dyda(4 + i) = -a2(1 + i) * (sinw * cosf + cosw * sinf + ecc(j) * sinw)
            dyda(5 + i) = fac3
            dyda(6 + i) = -a2(1 + i) * (sinw * cosf + cosw * sinf&
                    + ecc(j) * sinw) * x / 365.25d0
        enddo
    else
        do j = 1, npl
            i = 6 * (j - 1)
            call rv_hkl_exact(x, a2(i+1:i+6), y_pl(j), dyda(i+1:i+6))
            y = y + y_pl(j)
        enddo
    endif

    y = y + a2(6 * npl + ts)
    dyda(6 * npl + ts) = 1.d0

!    y = y + a2(6 * npl + 2 * ndset + 1) * x
!    y = y + a2(6 * npl + 2 * ndset + 2) + a2(6 * npl + 2 * ndset + 2) * x**2

    y = y + a2(6 * npl + 2 * ndset + 1) *x + a2(6 * npl + 2 * ndset + 2) * x**2

    dyda(6 * npl + ndset + 1) = x
    dyda(6 * npl + ndset + 2) = x**2
    !write(*,*), y, hkl

    do i = ts + 1, ndset
        dyda(6 * npl + i) = 0.d0
    enddo
    
 
 
    return
end


subroutine prepare_for_amoeba_kep(p, mp, np, y, a, ia, ma, mfit, funk, &
        ndata, x, z, dyda, ts, sig, hkl,jit_flag)
    use rv_optimizer_state
    implicit none
    integer :: ndata, MMAX, NDSMAX, ma, ts(ndata), mp, np
    integer :: mfit,idset,ndset,npl,jit_flag
    parameter(MMAX = 200, NDSMAX = 20) 
    REAL(8) :: p(mp, np), y(mp), a(MMAX), a2(mfit), fr, frjitt
    real(8) :: x(ndata), z(ndata)
    real(8) :: dyda(MMAX), sig(ndata), loglik
    parameter(fr = 0.05, frjitt = 0.05)
    integer :: i, j, k, ia(MMAX), idsmax(NDSMAX), hkl, gr_flag
    external funk

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    k = 0
    do j = 1, ma
        if(ia(j).ne.0) then
            k = k + 1
            p(1, k) = a(j)
            do i = 2, mfit + 1
                if (k.eq.(i - 1)) then
                    if (j>(6 * npl + ndset)) then
                        p(i, k) = (1 + frjitt) * (p(1, k) + 0.1)
                    else
                        if (mod(j, 5).eq.2) then
                            p(i, k) = (1 + fr) * (p(1, k) + 0.1)
                        else if (mod(j, 5).eq.3) then
                            p(i, k) = (1 + frjitt) * (p(1, k) + 0.1)
                        else
                            p(i, k) = (1 + fr) * (p(1, k) + 0.1)
                        endif
                    endif
                else
                    p(i, k) = p(1, k)
                endif
            enddo
        endif
    enddo
    if(rvopt(6)/=1.d0) then
        do i=2,mfit+1
            p(i,1:mfit)=p(1,1:mfit)+rvopt(6)*(p(i,1:mfit)-p(1,1:mfit))
        enddo
    endif
    do i = 2, mfit+1
        call rv_project_free(p(i,1:mfit), ia, ma, mfit, p(1,1:mfit))
    enddo
    do i = 1, mfit + 1
        do j = 1, mfit
            a2(j) = p(i, j)
        enddo
        call funk(ndata, x, z, a2, dyda, ma, mfit, ts, sig, loglik, &
                a, ia, hkl,jit_flag)
        y(i) = loglik
    enddo
    return
end

SUBROUTINE amoeba_kep(p, y, mp, np, ndim, ftol, funk, iter, ndata, x, z, &
        dyda, ma, ts, sig, a, ia, ytry, hkl,jit_flag)
    use rv_optimizer_state
    implicit none
    integer :: ndata 
    integer :: iter, mp, ndim, np, NMAX, ITMAX, MMAX, ma, ts(ndata)
    REAL(8) :: ftol, p(mp, np), y(mp), x(ndata), z(ndata)
    PARAMETER (NMAX = 20, ITMAX = 200000, MMAX = 200)
    real(8) :: dyda(MMAX), sig(ndata), loglik, a(MMAX)
    EXTERNAL funk
    integer :: i, ihi, ilo, inhi, j, m, n, ia(MMAX), hkl, jit_flag
    REAL(8) :: rtol, summ, swap, ysave, ytry, psum(ndim), amotry_kep
    integer :: opt_iterations
    logical :: opt_stop
    iter = 0
    opt_iterations=0
1   do n = 1, ndim
        summ = 0.d0
        do m = 1, ndim + 1
            summ = summ + p(m, n)
        enddo
        psum(n) = summ
    enddo
2   ilo = 1
    if (y(1)>y(2)) then
        ihi = 1
        inhi = 2
    else
        ihi = 2
        inhi = 1
    endif
    do i = 1, ndim + 1
        if(y(i)<=y(ilo)) ilo = i
        if(y(i)>y(ihi)) then
            inhi = ihi
            ihi = i
        else if(y(i)>y(inhi)) then
            if(i.ne.ihi) inhi = i
        endif
    enddo
    rtol = 2.d0 * abs(y(ihi) - y(ilo)) / (abs(y(ihi)) + abs(y(ilo)))
    opt_stop=budget_reached()
    if(rvopt(1)>0.d0) opt_stop=opt_stop .or. opt_iterations>=int(rvopt(1))
    if(rvopt(4)>0.d0 .and. rtol<ftol) then
        do i=1,ndim+1
            if(maxval(abs(p(i,1:ndim)-p(ilo,1:ndim))/max(1.d0,abs(p(ilo,1:ndim))))>rvopt(4)) exit
        enddo
        opt_stop=opt_stop .or. i>ndim+1
    else if(rvopt(4)==0.d0) then
        opt_stop=opt_stop .or. rtol<ftol
    endif
    if (opt_stop) then
        swap = y(1)
        y(1) = y(ilo)
        y(ilo) = swap
        do n = 1, ndim
            swap = p(1, n)
            p(1, n) = p(ilo, n)
            p(ilo, n) = swap
        enddo
        return
    endif
    if (iter>=ITMAX .and. rvopt(2)==0.d0) then
        write (*, *) 'ITMAX exceeded in amoeba'
        return
    endif
    opt_iterations=opt_iterations+1
    iter = iter + 2
    ytry = amotry_kep(p, y, psum, mp, np, ndim, funk, ihi, -1.0d0, ndata, x, z, &
            dyda, ma, ts, sig, a, ia, hkl,jit_flag)
    if (ytry<=y(ilo)) then
        ytry = amotry_kep(p, y, psum, mp, np, ndim, funk, ihi, 2.0d0, ndata, x, z, &
                dyda, ma, ts, sig, a, ia, hkl,jit_flag)
    else if (ytry>=y(inhi)) then
        ysave = y(ihi)
        ytry = amotry_kep(p, y, psum, mp, np, ndim, funk, ihi, 0.5d0, ndata, x, z, &
                dyda, ma, ts, sig, a, ia, hkl,jit_flag)

        if (ytry>=ysave) then
            do i = 1, ndim + 1
                if(i.ne.ilo)then
                    do j = 1, ndim
                        psum(j) = 0.5d0 * (p(i, j) + p(ilo, j))
                        p(i, j) = psum(j)
                    enddo
                    call funk(ndata, x, z, psum, dyda, ma, ndim, ts, sig, loglik, &
                            a, ia, hkl,jit_flag)
                    y(i) = loglik
                endif
            enddo
            iter = iter + ndim
            goto 1
        endif
    else
        iter = iter - 1
    endif
    goto 2
END
!(C) Copr. 1986-92 Numerical Recipes Software 0=M,173+9.

subroutine prepare_for_amoeba_dyn(p, mp, np, y, a, ia, ma, mfit, funk, &
        ndata, x, z, ts, sig, epsil, deltat, hkl, & 
        dynamical_planets, coplar_inc, jit_flag)
    use rv_optimizer_state
    implicit none        
    integer :: MMAX, NDSMAX, ma, ndset,  npl, ndata, idset
    integer :: mp, np, mfit, hkl, ts(ndata)
    parameter(MMAX = 200, NDSMAX = 20)
    REAL(8) :: p(mp, np), y(mp), a(MMAX), a2(mfit), fr, frjitt
    real(8) :: x(ndata), z(ndata)
    real(8) :: sig(ndata), loglik, epsil, deltat
    parameter(fr = 0.01, frjitt = 0.05)
    integer :: i, j, k, ia(MMAX), idsmax(NDSMAX), gr_flag, coplar_inc
    integer :: dynamical_planets(npl), jit_flag
    external funk

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    k = 0
    do j = 1, ma
        if(ia(j).ne.0) then
            k = k + 1
            p(1, k) = a(j)
            do i = 2, mfit + 1
                if (hkl.eq.0) then
                    if (k.eq.(i - 1)) then
                        if (j>(7 * npl + ndset)) then
                            p(i, k) = (1 + frjitt) * (p(1, k) + 0.1)
                        else
                            if (mod(j, 7).eq.2) then
                                p(i, k) = (1 + fr) * (p(1, k) + 0.1)
                            else if (mod(j, 7).eq.3) then
                                p(i, k) = (1 + frjitt) * (p(1, k) + 0.1)
                            else if (mod(j, 7).eq.6) then
                                p(i, k) = (1 + 0.2) * (p(1, k) + 0.1)
                            else if (mod(j, 7).eq.7) then
                                p(i, k) = (1 + 0.4) * (p(1, k) + 0.1)
                            else
                                p(i, k) = (1 + fr) * (p(1, k) + 0.1)
                            endif
                        endif
                    else
                        p(i, k) = p(1, k)
                    endif
                else
                    if (k.eq.(i - 1)) then
                        if (j>(7 * npl + ndset)) then
                            p(i, k) = (1 + frjitt) * (p(1, k) + 0.1)
                        else
                            if (mod(j, 7).eq.2) then
                                p(i, k) = (1 + fr) * (p(1, k) + 0.1)
                            else if (mod(j, 7).eq.3) then
                                p(i, k) = (1 + frjitt) * (p(1, k) + 0.0001)
                            else if (mod(j, 7).eq.4) then
                                p(i, k) = (1 + frjitt) * (p(1, k) + 0.0001)
                            else if (mod(j, 7).eq.6) then
                                p(i, k) = (1 + 0.2) * (p(1, k) + 0.1)
                            else if (mod(j, 7).eq.7) then
                                p(i, k) = (1 + 0.4) * (p(1, k) + 0.1)
                            else
                                p(i, k) = (1 + fr) * (p(1, k) + 0.1)
                            endif
                        endif
                    else
                        p(i, k) = p(1, k)
                    endif
                endif
            enddo
        endif
    enddo

    if(rvopt(6)/=1.d0) then
        do i=2,mfit+1
            p(i,1:mfit)=p(1,1:mfit)+rvopt(6)*(p(i,1:mfit)-p(1,1:mfit))
        enddo
    endif
    do i = 2, mfit+1
        call rv_project_free(p(i,1:mfit), ia, ma, mfit, p(1,1:mfit))
    enddo
    do i = 1, mfit + 1
        do j = 1, mfit
            a2(j) = p(i, j)
        enddo
        call funk(ndata, x, z, a2, ma, mfit, ts, sig, loglik, &
                a, ia, epsil, deltat, hkl, & 
                dynamical_planets, coplar_inc, jit_flag)
        y(i) = loglik
    enddo

    return
end

SUBROUTINE amoeba_dyn(p, y, mp, np, ndim, ftol, funk, iter, ndata, x, z, &
        ma, ts, sig, a, ia, epsil, deltat, hkl, npl, &
        dynamical_planets, coplar_inc, jit_flag)
    use rv_optimizer_state
    implicit none
    integer :: iter, mp, ndim, np, NMAX, ITMAX, MMAX, ma, ts(ndata), ndata
    REAL(8) :: ftol, p(mp, np), y(mp), x(ndata), z(ndata)
    PARAMETER (NMAX = 20, ITMAX = 50000, MMAX = 200)
    real(8) :: sig(ndata), loglik, a(MMAX), deltat
    EXTERNAL funk
    integer :: i, ihi, ilo, inhi, j, m, n, ia(MMAX), hkl, npl, jit_flag
    integer :: dynamical_planets(npl), coplar_inc
    REAL(8) :: rtol, summ, swap, ysave, ytry, psum(ndim), amotry_dyn, epsil
    integer :: opt_iterations
    logical :: opt_stop
    iter = 0
    opt_iterations=0
11  do n = 1, ndim
        summ = 0.d0
        do m = 1, ndim + 1
            summ = summ + p(m, n)
        enddo
        psum(n) = summ
    enddo
22  ilo = 1
    if (y(1)>y(2)) then
        ihi = 1
        inhi = 2
    else
        ihi = 2
        inhi = 1
    endif
    do i = 1, ndim + 1
        if(y(i)<=y(ilo)) ilo = i
        if(y(i)>y(ihi)) then
            inhi = ihi
            ihi = i
        else if(y(i)>y(inhi)) then
            if(i.ne.ihi) inhi = i
        endif
    enddo
    rtol = 2.d0 * abs(y(ihi) - y(ilo)) / (abs(y(ihi)) + abs(y(ilo)))
    opt_stop=budget_reached()
    if(rvopt(1)>0.d0) opt_stop=opt_stop .or. opt_iterations>=int(rvopt(1))
    if(rvopt(4)>0.d0 .and. rtol<ftol) then
        do i=1,ndim+1
            if(maxval(abs(p(i,1:ndim)-p(ilo,1:ndim))/max(1.d0,abs(p(ilo,1:ndim))))>rvopt(4)) exit
        enddo
        opt_stop=opt_stop .or. i>ndim+1
    else if(rvopt(4)==0.d0) then
        opt_stop=opt_stop .or. rtol<ftol
    endif
    if (opt_stop) then
        swap = y(1)
        y(1) = y(ilo)
        y(ilo) = swap
        do n = 1, ndim
            swap = p(1, n)
            p(1, n) = p(ilo, n)
            p(ilo, n) = swap
        enddo
        return
    endif
    if (iter>=ITMAX .and. rvopt(2)==0.d0) then
        write (*, *) 'ITMAX exceeded in amoeba'
        return
    endif
    
    
    
    
    opt_iterations=opt_iterations+1
    iter = iter + 2
    ytry = amotry_dyn(p, y, psum, mp, np, ndim, funk, ihi, -1.0d0, ndata, x, z, &
            ma, ts, sig, a, ia, epsil, deltat, hkl, npl, &
            dynamical_planets, coplar_inc,jit_flag)
    if (ytry<=y(ilo)) then
        ytry = amotry_dyn(p, y, psum, mp, np, ndim, funk, ihi, 2.0d0, ndata, x, z, &
                ma, ts, sig, a, ia, epsil, deltat, hkl, npl, & 
                dynamical_planets, coplar_inc, jit_flag)
    else if (ytry>=y(inhi)) then
        ysave = y(ihi)
        ytry = amotry_dyn(p, y, psum, mp, np, ndim, funk, ihi, 0.5d0, ndata, x, z, &
                ma, ts, sig, a, ia, epsil, deltat, hkl, npl, & 
                dynamical_planets, coplar_inc, jit_flag)
        if (ytry>=ysave) then
            do i = 1, ndim + 1
                if(i.ne.ilo)then
                    do j = 1, ndim
                        psum(j) = 0.5d0 * (p(i, j) + p(ilo, j))
                        p(i, j) = psum(j)
                    enddo
                    call funk(ndata, x, z, psum, ma, ndim, ts, sig, loglik, &
                            a, ia, epsil, deltat, hkl, &
                            dynamical_planets, coplar_inc, jit_flag)
                    y(i) = loglik
                endif
            enddo
            iter = iter + ndim
            goto 11
        endif
    else
        iter = iter - 1
    endif
    goto 22
END
!  (C) Copr. 1986-92 Numerical Recipes Software 0=M,173+9.

FUNCTION amotry_kep(p, y, psum, mp, np, ndim, funk, ihi, fac, ndata, x, z, &
        dyda, ma, ts, sig, a, ia, hkl, jit_flag)
    use rv_optimizer_state, only: rv_project_free
    implicit none
    integer :: ihi, mp, ndim, np, NMAX, MMAX, ma, ts(ndata), ndata
    PARAMETER (NMAX = 20, MMAX = 200)
    REAL(8) :: amotry_kep, fac, p(mp, np), psum(np), y(mp), x(ndata), z(ndata)
    real(8) :: dyda(MMAX), sig(ndata), loglik
    EXTERNAL funk
    integer :: j, ia(MMAX), hkl, jit_flag
    REAL(8) :: fac1, fac2, ytry, ptry(ndim), a(MMAX)
    
    fac1 = (1.0d0 - fac) / ndim
    fac2 = fac1 - fac
    
    do j = 1, ndim
        ptry(j) = psum(j) * fac1 - p(ihi, j) * fac2
    enddo
    call rv_project_free(ptry, ia, ma, ndim)
    call funk(ndata, x, z, ptry, dyda, ma, ndim, ts, sig, loglik, &
            a, ia, hkl,jit_flag)

    ytry = loglik
    if (ytry<y(ihi)) then
        y(ihi) = ytry
        do j = 1, ndim
            psum(j) = psum(j) - p(ihi, j) + ptry(j)
            p(ihi, j) = ptry(j)
        enddo
    endif
    amotry_kep = ytry
    return
END
!  (C) Copr. 1986-92 Numerical Recipes Software 0=M,173+9.

FUNCTION amotry_dyn(p, y, psum, mp, np, ndim, funk, ihi, fac, ndata, x, z, &
        ma, ts, sig, a, ia, epsil, deltat, hkl, npl, &
        dynamical_planets, coplar_inc, jit_flag)
    use rv_optimizer_state, only: rv_project_free
    implicit none
    integer ::  ihi, mp, ndim, np, NMAX, MMAX, ma, ts(ndata), ndata
    PARAMETER (NMAX = 20, MMAX = 200)
    REAL(8) :: amotry_dyn, fac, p(mp, np), psum(np), y(mp), x(ndata), z(ndata), &
            epsil, deltat
    real(8) :: sig(ndata), loglik
    EXTERNAL funk
    integer ::  j, ia(MMAX), hkl, npl, jit_flag
    REAL(8) :: fac1, fac2, ytry, ptry(ndim), a(MMAX)
    integer :: dynamical_planets(npl), coplar_inc
    fac1 = (1.0d0 - fac) / ndim
    fac2 = fac1 - fac
    do j = 1, ndim
        ptry(j) = psum(j) * fac1 - p(ihi, j) * fac2
    enddo
    
    call rv_project_free(ptry, ia, ma, ndim)
    call funk(ndata, x, z, ptry, ma, ndim, ts, sig, loglik, &
            a, ia, epsil, deltat, hkl, &
            dynamical_planets, coplar_inc, jit_flag)
           

    ytry = loglik
    if (ytry<y(ihi)) then
        y(ihi) = ytry
        do j = 1, ndim
            psum(j) = psum(j) - p(ihi, j) + ptry(j)
            p(ihi, j) = ptry(j)
        enddo
    endif
    amotry_dyn = ytry
    return
END

subroutine transit_tperi(per, ecc, om, ma, epoch, t_peri, t_transit)
    implicit none
    real(8) :: per, om, ma, E, ecc, epoch, t_peri, t_transit
    real(8) :: PI, TWOPI, per_days
    parameter (PI = 3.14159265358979d0)
    parameter (TWOPI = 2.0 * PI)

    per_days = per / 8.64d4

    write(*,*) per_days, om, ma, ecc, epoch
    E = 2.0 * datan(dsqrt(((1.0 - ecc) / (1.0 + ecc))) * &
            dtan((PI / 4.0) - (om / 2.0)))

    write(*,*) E
    t_peri = epoch - ((ma / TWOPI) * per_days)
    t_transit = t_peri + (E + ecc * dsin(E)) * (per_days / TWOPI)

    return
end

subroutine MA_J_kepamo (a, ma, npl, m0, mass, ap, hkl, gr_flag)
    implicit none
    real(8) :: m0, PI, TWOPI, THIRD, GMSUN, dm, MSUN
    integer :: npl, ma, i, j, NPLMAX, hkl, gr_flag
    parameter (NPLMAX = 10)
    real(8) :: mm(NPLMAX), ecc, corr
    real(8) :: a(ma), mass(NPLMAX), ap(NPLMAX), mpold(NPLMAX), mtotal
    parameter (THIRD = 1.d0 / 3.d0)
    parameter (PI = 3.14159265358979d0, TWOPI = 2.d0 * PI)
    parameter (GMSUN = 1.32712440018d20, MSUN = 1.32712440018d20)

    !G is set to be unit, and s, m, kg as unit of time, length and mass expectively.

    do j = 1, npl
        i = 6 * (j - 1)
        mm(j) = 2.d0 * PI / (a(i + 2) * 8.64d4)
    enddo

    do i = 0, npl - 1
        if (hkl.eq.0) then
            ecc = a(6 * i + 3)
        else
            ecc = dsqrt(a(6 * i + 3)**2 + a(6 * i + 4)**2)    !! only for h, k
        endif

        mass(1) = m0
        mpold(i + 1) = 0.d0
        dm = 10.d0
        do while (dm>0)
            if (i.eq.0) then
                mtotal = m0
                mass(i + 2) = abs(a(6 * i + 1)) * (TWOPI / mm(i + 1) * (m0 + mpold(i + 1))**2 / &
                        (TWOPI * GMSUN))**THIRD * &
                        dsqrt(1.d0 - ecc**2)
            else
                mtotal = m0
                do j = 0, i - 1
                    mtotal = mtotal + mass(j + 2)
                enddo
                mass(i + 2) = abs(a(6 * i + 1)) * (TWOPI / mm(i + 1) * (mtotal&
                        + mpold(i + 1))**2 / (TWOPI * GMSUN))**THIRD * &
                        dsqrt(1.d0 - ecc**2)
            endif

            dm = dabs(mass(i + 2) - mpold(i + 1)) / mass(i + 2)
            mpold(i + 1) = mass(i + 2)
        enddo

        ap(i + 1) = (GMSUN * (mtotal + mass(i + 2)) * (1.d0 / mm(i + 1))&
                **2)**THIRD
    enddo

    do i = 1, npl + 1
        mass(i) = mass(i) * MSUN
    enddo

    if(gr_flag.ne.0) then
        do i = 1, npl
            j = 6 * (i - 1)
            if (hkl.eq.0) then
                ecc = a(j + 3)
            else
                ecc = sqrt(a(j + 3)**2 + a(j + 4)**2)
            endif
            ! Jacobi elements use the total enclosed gravitational mass.
            call gr_corr(ap(i), ecc, sum(mass(1:i+1)), corr)
            a(j + 6) = corr * 365.25d0 * 86400.d0
        enddo
    endif
    return
end

subroutine gr_corr(a, e, gmi, corr)
    implicit none
    real(8) :: a, e, T, PI, c, GMSUN, AU
    real(8) :: corr, THIRD, gmi
    parameter (PI = 3.14159265358979d0)
    parameter (c = 299792458.0d0)
    parameter (GMSUN = 1.32712440018d20, AU = 1.49597892d13)
    parameter (THIRD = 1.d0 / 3.d0)

    T = 2.0d0 * PI * sqrt((a**3.0d0) / (gmi))
    corr = (24.0d0 * (PI**3.0d0) * (a**2.0d0)) / ((T**2.0d0) * &
            (c**2.0d0) * (1.0d0 - e**2.0d0))
    corr = corr / T

    return
end

subroutine io_write_bf_ewcop_fin_dynamo (a, covar, t, ys, &
        ndata, ts, ma, mfit, t0, t_max, sigs, chisq, rms, loglik, &
        writeflag_RV, writeflag_best_par, writeflag_fit, epsil, &
        deltat, nt, model_max, model_min, hkl, wdot, u_wdot, &
        dynamical_planets, &
        res_array, fit_return, &
        bestpar_1, bestpar_2, bestpar_3, bestpar_4, &
        fit_array, coplar_inc,jit_flag)
    use rv_optimizer_state, only: rv_reduced_chi2, rv_publish_prior, rv_prior_flags, rv_constraints_active, rv_bound_results
    implicit none
    integer :: ndata, nt
    real(8) :: PI
    integer :: MMAX, NDSMAX, NPLMAX
    parameter (PI = 3.14159265358979d0, MMAX = 200, NDSMAX = 20, NPLMAX = 10)
    real(8) :: a(MMAX), t(ndata), ymod(max(ndata,nt)), ys(ndata)
    real(8) :: covar(MMAX, MMAX), AU, day
    real(8) :: rms, mstar, sini(NPLMAX), mass(NPLMAX), ap(NPLMAX)
    integer :: grid_ts(nt), ts(ndata), nbod, writeflag_RV, gr_flag
    integer :: writeflag_best_par, writeflag_fit, hkl
    real(8) :: t0, dt, t_max, chisq, loglik, dy, sig2i, twopi
    real(8) :: x(nt), sigs(ndata)
    integer :: i, j, npl, ndset,  idset, mfit, ma, idsmax(NDSMAX)
    real(8) :: xj(NPLMAX), yj(NPLMAX),  zj(NPLMAX) 
    real(8) :: vxj(NPLMAX), vyj(NPLMAX), vzj(NPLMAX)
    real(8) :: rpl(NPLMAX), rhill(NPLMAX), deltat, epsil
    real(8) :: j_mass(NPLMAX)
    real(4) :: model_max, model_min
    real(8) :: wdot(NPLMAX), u_wdot(NPLMAX), best_w, best_we
    integer :: dynamical_planets(npl), coplar_inc, jit_flag
    real(8) :: ymod_pl(npl,max(ndata,nt)), fixed_jitt
    
    parameter (AU = 1.49597892d11, day = 86400.d0)

    real(8) :: res_array(ndata, 6+npl)
    real(8) :: fit_return(4), fit_array(nt, 2+npl)
    real(8) :: bestpar_1(npl, 17, 2), bestpar_2(ndset, 2)
    real(8) :: bestpar_3(ndset, 2), bestpar_4(9 + 2 * npl)

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag
    common mstar, sini

    nbod = npl + 1
    rms = 0.d0
    twopi = 2.0d0 * PI


    if (coplar_inc.ne.0) then
        do i = 2, npl
             j = 7 * (i - 1)
             a(j + 6) = a(6)
        enddo
    endif

    if (jit_flag.ne.0) then  
        fixed_jitt = a(7 * npl + ndset + 1)
        do i = 2, ndset
            a(7 * npl + ndset + i) = fixed_jitt
        enddo
    endif 

    call RVKEP_dynamo(t, a, ymod, ymod_pl, ma, ndata, epsil, deltat, hkl, &
            dynamical_planets, ts, coplar_inc)

    if (.not.rv_constraints_active) then
        do i = 1, npl
            j = 7 * (i - 1)

            if (hkl.eq.0) then
                !a(j+2) = 2.d0*PI/(a(j+2)*8.64d4)
                if (a(j + 2)<0.d0) then  !if P<0, set P>0
                    a(j + 2) = dabs(a(j + 2))
                endif

                if (a(j + 1)<0.d0) then  !if K<0, set K>0 and w = w+PI
                    a(j + 4) = a(j + 4) + PI
                    a(j + 1) = dabs(a(j + 1))
                    if (a(j + 4)>2.d0 * PI) a(j + 4) = a(j + 4) - 2.d0 * PI
                endif
                if (a(j + 3)<0.d0) then  !if e<0, set e>0 and w=w+PI, M0=M0-PI
                    a(j + 3) = dabs(a(j + 3))
                    a(j + 4) = a(j + 4) + PI
                    if (a(j + 4)>2.d0 * PI) a(j + 4) = a(j + 4) - 2.d0 * PI
                    a(j + 5) = a(j + 5) - PI
                    if (a(j + 5)<0.d0) a(j + 5) = a(j + 5) + 2.d0 * PI
                endif
                if(a(j + 3)>=1.d0) then !if e>=1 set it to 0.99 to prevent errors
                    a(j + 3) = 0.99d0
                endif
                if (a(j + 4)<0.d0) a(j + 4) = dmod(a(j + 4) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 5)<0.d0) a(j + 5) = dmod(a(j + 5) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 4)>2.d0 * PI) a(j + 4) = dmod(a(j + 4), 2.d0 * PI)
                if (a(j + 5)>2.d0 * PI) a(j + 5) = dmod(a(j + 5), 2.d0 * PI)
                if (a(j + 6)<0.d0) a(j + 6) = dmod(a(j + 6) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 7)<0.d0) a(j + 7) = dmod(a(j + 7) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 6)>2.d0 * PI) a(j + 6) = dmod(a(j + 6), 2.d0 * PI)
                if (a(j + 7)>2.d0 * PI) a(j + 7) = dmod(a(j + 7), 2.d0 * PI)
            else
                if (a(j + 2)<0.d0) then !if P<0, set P>0
                    a(j + 2) = dabs(a(j + 2))
                endif

                if (a(j + 1)<0.d0) then !if K<0, set K>0 and w = w+PI
                    a(j + 4) = -1.d0 * a(j + 4) !which is h = -h, k = -k
                    a(j + 3) = -1.d0 * a(j + 3)
                    a(j + 5) = a(j + 5) + PI
                    a(j + 1) = dabs(a(j + 1))
                endif

                if (a(j + 5)<0.d0) a(j + 5) = dmod(a(j + 5) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 6)<0.d0) a(j + 6) = dmod(a(j + 6) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 7)<0.d0) a(j + 7) = dmod(a(j + 7) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 5)>2.d0 * PI) a(j + 5) = dmod(a(j + 5), 2.d0 * PI)
                if (a(j + 6)>2.d0 * PI) a(j + 6) = dmod(a(j + 6), 2.d0 * PI)
                if (a(j + 7)>2.d0 * PI) a(j + 7) = dmod(a(j + 7), 2.d0 * PI)
            endif
        enddo

     

    endif

    do i = 1, ndata
        idset = ts(i)

        ys(i) = ys(i) - a(7 * npl + idset)&
                - a(7 * npl + 2 * ndset + 1) * (t(i) / 8.64d4)&
                - a(7 * npl + 2 * ndset + 2) * (t(i) / 8.64d4)**2

        if (writeflag_RV>0) then
 
            res_array(i, :) = (/ t0 + t(i) / 8.64d4,  ys(i)&
                    + a(7 * npl + 2 * ndset + 1) * (t(i) / 8.64d4)&
                    + a(7 * npl + 2 * ndset + 2) * (t(i) / 8.64d4)**2, &
                    sigs(i), dble(ts(i)), ys(i) - ymod(i), ymod(i), &
                            (ymod_pl(j,i), j=1,npl)/)                              
                            
        endif

        sig2i = 1.d0 / (sigs(i)**2 + a(7 * npl + ndset + idset)**2)
        dy = ys(i) - ymod(i)
        chisq = chisq + dy * dy * sig2i
        loglik = loglik - 0.5 * dy * dy * sig2i - &
                0.5 * dlog(twopi * (sigs(i)**2&
                        + a(7 * npl + ndset + idset)**2))
        rms = rms + dy**2
    enddo

    rms = dsqrt(rms / dble(ndata))
    call rv_publish_prior(a, rv_prior_flags, ma, loglik, covar)
    fit_return = (/ loglik, rv_reduced_chi2(chisq, ndata, mfit), chisq, rms /)

    if(writeflag_best_par>0) then
        do j = 1, npl
            i = 7 * (j - 1)

            if (hkl.eq.0) then
                best_w = a(i + 4) * 180.d0 / PI
                best_we = dsqrt(covar(i + 4, i + 4)) * 180.d0 / PI
            else
                best_w = a(i + 4)
                best_we = dsqrt(covar(i + 4, i + 4))
            endif

!            write(*,*)"incl1", dmod(a(i + 6) * 180.d0 / PI, 180.d0)
            bestpar_1(j, :, 1) = (/ a(i + 1), a(i + 2) / 8.64d4, a(i + 3), &
                    best_w, a(i + 5) * 180.d0 / PI, &
                    merge(a(i + 6) * 180.d0 / PI, dmod(a(i + 6) * 180.d0 / PI, 360.d0), rv_constraints_active), &
                    merge(a(i + 7) * 180.d0 / PI, dmod(a(i + 7) * 180.d0 / PI, 360.d0), rv_constraints_active), wdot(j), &
                    0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0 /)
            bestpar_1(j, :, 2) = (/ dsqrt(covar(i + 1, i + 1)), &
                    dsqrt(covar(i + 2, i + 2)) / day, &
                    dsqrt(covar(i + 3, i + 3)), best_we, &
                    dsqrt(covar(i + 5, i + 5)) * 180.d0 / PI, &
                    dsqrt(covar(i + 6, i + 6)) * 180.d0 / PI, &
                    dsqrt(covar(i + 7, i + 7)) * 180.d0 / PI, &
                    u_wdot(j), &
                    0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0 /)
        enddo

        do j = 1, ndset
            i = 7 * npl + j
            bestpar_2(j, :) = (/ a(i), dsqrt(covar(i, i)) /)

            bestpar_3(j, :) = (/ a(7 * npl + ndset + j), &
                    dsqrt(covar(7 * npl + ndset + j, 7 * npl + ndset + j)) /)
        enddo

        call MA_J_cop_fin (a, ma, npl, mstar, mass, ap, hkl)

        call GENINIT_J3_ewcop (nbod, ap, a, &
                mass, xj, yj, zj, vxj, vyj, vzj, rpl, rhill, hkl)

        
        do j = 1, npl + 1
            j_mass(j) = mass(j) / 1.26686534d17
        enddo

        bestpar_4 = (/ a(7 * npl + 2 * ndset + 1), &
                dsqrt(covar(7 * npl + 2 * ndset + 1, 7 * npl + 2 * ndset + 1)), &
                a(7 * npl + 2 * ndset + 2), &
                dsqrt(covar(7 * npl + 2 * ndset + 2, 7 * npl + 2 * ndset + 2)), &
                dble(ndata), dble(mfit), rms, &
                rv_reduced_chi2(chisq, ndata, mfit), t0, (j_mass(i + 1), i = 1, npl), &
                (ap(i) / 1.49597892d11, i = 1, npl) /)
    endif

    if (writeflag_best_par>0) then
        call rv_bound_results(bestpar_1, bestpar_2, bestpar_3, bestpar_4, npl, ndset, 'amoeba_dyn')
    endif

    if(writeflag_fit>0) then
        ! t is in seconds relative to the orbital epoch t0.
        dt = ((t_max - t0) + model_max - minval(t) / 8.64d4 + model_min) / dble(nt - 1)

        do i = 1, nt
            x(i) = minval(t) + ((i - 1) * dt - model_min) * 8.64d4
        enddo

        grid_ts = 1
        call RVKEP_dynamo (x, a, ymod, ymod_pl, ma, nt, epsil, deltat, hkl, &
                dynamical_planets, grid_ts, coplar_inc)
                
        do i = 1, nt
            fit_array(i, :) = (/ t0 + x(i) / 8.64d4, &
                    ymod(i) + a(7 * npl + 2 * ndset + 1) * (x(i) / 8.64d4)&
                            + a(7 * npl + 2 * ndset + 2) * (x(i) / 8.64d4)**2 &
                            ,(ymod_pl(j,i), j=1,npl)/)
        enddo
    endif

    return
end

subroutine io_write_bf_ewcop_fin_dynlm (a, covar, t, ys, ndata, ts, &
             ma, mfit, t0, t_max, sigs, chisq, rms, writeflag_RV, &
             writeflag_best_par, writeflag_fit, jitter, epsil, deltat, &
             nt, model_max, model_min, hkl, wdot, u_wdot, &
             res_array, fit_return, &
             bestpar_1, bestpar_2, bestpar_3, bestpar_4, &
             fit_array, coplar_inc,jit_flag, &
        dynamical_planets)
    use rv_optimizer_state, only: rv_reduced_chi2, rv_publish_prior, rv_prior_flags, rv_constraints_active, rv_bound_results
    implicit none
    integer :: ndata, nt
    real(8) :: PI
    integer :: MMAX, NDSMAX, NPLMAX
    parameter (PI = 3.14159265358979d0, MMAX = 200, NDSMAX = 20, NPLMAX = 10)
    real(8) :: a(MMAX), t(ndata), ymod(max(ndata,nt)), ys(ndata)
    real(8) :: covar(MMAX, MMAX), AU, day, loglik, dy, twopi
    real(8) :: rms, mstar, sini, mass(NPLMAX), ap(NPLMAX)
    integer :: ts(ndata), grid_ts(nt), nbod, writeflag_RV, gr_flag
    integer :: writeflag_best_par, writeflag_fit, coplar_inc,jit_flag
    real(8) :: t0, dt, t_max, chisq, deltat, epsil, sig2i
    real(8) :: x(nt), sigs(ndata), jitter(NDSMAX)
    integer :: i, j, npl, ndset, idset, mfit, ma, idsmax(NDSMAX), hkl
    real(8) :: j_mass(NPLMAX)
    real(4) :: model_max, model_min
    parameter (AU = 1.49597892d11, day = 86400.d0)
    real(8) :: wdot(NPLMAX), u_wdot(NPLMAX), best_w, best_we
    real(8) :: ymod_pl(npl,max(ndata,nt))
    real(8) :: res_array(ndata, 6 + npl)
    real(8) :: fit_return(4), fit_array(nt, 2 + npl)
    real(8) :: bestpar_1(npl, 17, 2), bestpar_2(ndset, 2)
    real(8) :: bestpar_3(ndset, 2), bestpar_4(9 + 2 * npl)

    integer :: dynamical_planets(npl)

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag
    common mstar, sini

    nbod = npl + 1
    rms = 0.d0
    twopi = 2.0d0 * PI 
    chisq = 0
    loglik = 0.d0

    call RVKEP_dynamo(t, a, ymod, ymod_pl, ma, ndata, epsil, deltat, &
            hkl, dynamical_planets, ts, coplar_inc)
    call MA_J_cop_fin (a, ma, npl, mstar, mass, ap, hkl)

    if (.not.rv_constraints_active) then
        do i = 1, npl
            j = 7 * (i - 1)

            if (hkl.eq.0) then
                !a(j+2) = 2.d0*PI/(a(j+2)*8.64d4)
                if (a(j + 2)<0.d0) then  ! if P<0, set P>0
                    a(j + 2) = abs(a(j + 2))
                endif

                if (a(j + 1)<0.d0) then !if K<0, set K>0 and w = w+PI
                    a(j + 4) = a(j + 4) + PI
                    a(j + 1) = abs(a(j + 1))
                    if (a(j + 4)>2.d0 * PI) a(j + 4) = a(j + 4) - 2.d0 * PI
                endif
                if (a(j + 3)<0.d0) then !if e<0, set e>0 and w=w+PI, M0=M0-PI
                    a(j + 3) = abs(a(j + 3))
                    a(j + 4) = a(j + 4) + PI
                    if (a(j + 4)>2.d0 * PI) a(j + 4) = a(j + 4) - 2.d0 * PI
                    a(j + 5) = a(j + 5) - PI
                    if (a(j + 5)<0.d0) a(j + 5) = a(j + 5) + 2.d0 * PI
                endif
                if(a(j + 3)>=1.d0) then !if e>=1 set it to 0.99 to prevent errors
                    a(j + 3) = 0.99d0
                endif
                if (a(j + 4)<0.d0) a(j + 4) = dmod(a(j + 4) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 5)<0.d0) a(j + 5) = dmod(a(j + 5) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 4)>2.d0 * PI) a(j + 4) = dmod(a(j + 4), 2.d0 * PI)
                if (a(j + 5)>2.d0 * PI) a(j + 5) = dmod(a(j + 5), 2.d0 * PI)
                if (a(j + 6)<0.d0) a(j + 6) = dmod(a(j + 6) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 7)<0.d0) a(j + 7) = dmod(a(j + 7) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 6)>2.d0 * PI) a(j + 6) = dmod(a(j + 6), 2.d0 * PI)
                if (a(j + 7)>2.d0 * PI) a(j + 7) = dmod(a(j + 7), 2.d0 * PI)
            else
                if (a(j + 2)<0.d0) then  ! if P<0, set P>0
                    a(j + 2) = abs(a(j + 2))
                endif

                if (a(j + 1)<0.d0) then !if K<0, set K>0 and w = w+PI
                    a(j + 4) = -1.d0 * a(j + 4) !which is h = -h, k = -k
                    a(j + 3) = -1.d0 * a(j + 3)
                    a(j + 5) = a(j + 5) + PI
                    a(j + 1) = abs(a(j + 1))
                endif

                if (a(j + 5)<0.d0) a(j + 5) = dmod(a(j + 5) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 6)<0.d0) a(j + 6) = dmod(a(j + 6) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 7)<0.d0) a(j + 7) = dmod(a(j + 7) + 2.d0 * PI, 2.d0 * PI)
                if (a(j + 5)>2.d0 * PI) a(j + 5) = dmod(a(j + 5), 2.d0 * PI)
                if (a(j + 6)>2.d0 * PI) a(j + 6) = dmod(a(j + 6), 2.d0 * PI)
                if (a(j + 7)>2.d0 * PI) a(j + 7) = dmod(a(j + 7), 2.d0 * PI)
            endif
        enddo

    endif

    do i = 1, ndata
        idset = ts(i)

        ys(i) = ys(i) - a(7 * npl + idset)&
                - a(7 * npl + ndset + 1) * (t(i) / 86400.d0)&
                - a(7 * npl + ndset + 2) * (t(i) / 86400.d0)**2

        if (writeflag_RV>0) then

            res_array(i, :) = (/ t0 + t(i) / 8.64d4,  ys(i)&
                    + a(7 * npl + ndset + 1) * (t(i) / 8.64d4)&
                    + a(7 * npl + ndset + 2) * (t(i) / 8.64d4)**2, &
                     sigs(i), dble(ts(i)), ys(i) - ymod(i), ymod(i), &
                            (ymod_pl(j,i), j=1,npl)/)                              
                            
        endif

        sig2i = 1.d0 / (sigs(i)**2 + jitter(idset)**2)
        dy = ys(i) - ymod(i)
        chisq = chisq + dy * dy * sig2i
        loglik = loglik - 0.5 * dy * dy * sig2i - &
                0.5 * dlog(twopi * (sigs(i)**2&
                        + jitter(idset)**2))
        rms = rms + dy**2
    enddo

    rms = dsqrt(rms / dble(ndata))
    call rv_publish_prior(a, rv_prior_flags, ma, loglik, covar)
    fit_return = (/ loglik, rv_reduced_chi2(chisq, ndata, mfit), chisq, rms /)

    if(writeflag_best_par>0) then
        do j = 1, npl
            i = 7 * (j - 1)

            if (hkl.eq.0) then
                best_w = a(i + 4) * 180.d0 / PI
                best_we = dsqrt(covar(i + 4, i + 4)) * 180.d0 / PI
            else
                best_w = a(i + 4)
                best_we = dsqrt(covar(i + 4, i + 4))
            endif

            bestpar_1(j, :, 1) = (/ a(i + 1), a(i + 2) / 8.64d4, a(i + 3), &
                    best_w, a(i + 5) * 180.d0 / PI, &
                    merge(a(i + 6) * 180.d0 / PI, dmod(a(i + 6) * 180.d0 / PI, 360.d0), rv_constraints_active), &
                    merge(a(i + 7) * 180.d0 / PI, dmod(a(i + 7) * 180.d0 / PI, 360.d0), rv_constraints_active), wdot(j), &
                    0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0 /)
            bestpar_1(j, :, 2) = (/ dsqrt(covar(i + 1, i + 1)), &
                    dsqrt(covar(i + 2, i + 2)) / 8.64d4, &
                    dsqrt(covar(i + 3, i + 3)), best_we, &
                    dsqrt(covar(i + 5, i + 5)) * 180.d0 / PI, &
                    dmod(dsqrt(covar(i + 6, i + 6)) * 180.d0 / PI, 360.d0), &
                    dmod(dsqrt(covar(i + 7, i + 7)) * 180.d0 / PI, 360.d0), &
                    u_wdot(j), &
                    0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0 /)
        enddo

        do j = 1, ndset
            i = 7 * npl + j
            bestpar_2(j, :) = (/ a(i), dsqrt(covar(i, i)) /)

            bestpar_3(j, :) = (/ jitter(j), 0.d0 /)
        enddo

        do j = 1, npl + 1
            j_mass(j) = mass(j) / 1.26686534d17
        enddo

        bestpar_4 = (/ a(7 * npl + ndset + 1), &
                dsqrt(covar(7 * npl + ndset + 1, 7 * npl + ndset + 1)), &
                a(7 * npl + ndset + 2), &
                dsqrt(covar(7 * npl + ndset + 2, 7 * npl + ndset + 2)), &
                dble(ndata), dble(mfit), rms, &
                rv_reduced_chi2(chisq, ndata, mfit), t0, (j_mass(i + 1), i = 1, npl), &
                (ap(i) / 1.49597892d11, i = 1, npl) /)
    endif

    if (writeflag_best_par>0) then
        call rv_bound_results(bestpar_1, bestpar_2, bestpar_3, bestpar_4, npl, ndset, 'lm_dyn')
    endif

    if(writeflag_fit>0) then
        ! t is in seconds relative to the orbital epoch t0.
        dt = ((t_max - t0) + model_max - minval(t) / 8.64d4 + model_min) / dble(nt - 1)
        do i = 1, nt
            x(i) = minval(t) + ((i - 1) * dt - model_min) * 8.64d4
        enddo
        grid_ts = 1
        call RVKEP_dynamo(x, a, ymod, ymod_pl, ma, nt, epsil, deltat, &
                hkl, dynamical_planets, grid_ts, coplar_inc)
        do i = 1, nt
!            write(*,*) i,ymod(i), a(7 * npl * ndset + 1), & 
!                                   a(7 * npl * ndset + 2),(ymod_pl(j,i),j=1,npl)                 

            fit_array(i, :) = (/ t0 + x(i) / 8.64d4, &
                    ymod(i) + a(7 * npl + ndset + 1) * (x(i) / 8.64d4)&
                            + a(7 * npl + ndset + 2) * (x(i) / 8.64d4)**2, &
                            (ymod_pl(j,i), j=1,npl)/)

        enddo
    endif
    return
end

subroutine RVKEP_keplm(x, a, y, y_pl, dyda, ma, ts, hkl)
    use rv_optimizer_state, only: rv_stellar_mass, rv_constraints_active, rv_lower, rv_upper, rv_valid_orbits
    implicit none
    integer :: ma, ts, hkl, npl, ndset, idsmax(20), idset, gr_flag
    integer :: i, j, packed_size
    real(8) :: x, a(ma), y, y_pl(10), dyda(ma), pi, step, yp, ym
    real(8) :: packed(200), scratch(200), trial(200), parts(10)
    real(8) :: mass(10), axes(10), upper_value, lower_value
    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    ! LM holds jitter separately; the shared evaluator reserves its slots.
    pi = acos(-1.d0)
    if (.not.rv_constraints_active) then
        do i = 1, npl
            j = 6*(i-1)
            a(j+2) = abs(a(j+2))
            if (a(j+1)<0.d0) then
                a(j+1) = abs(a(j+1))
                if (hkl.eq.0) then
                    a(j+4) = a(j+4)+pi
                else
                    a(j+3:j+4) = -a(j+3:j+4)
                    a(j+5) = a(j+5)+pi
                endif
            endif
            if (hkl.eq.0 .and. a(j+3)<0.d0) then
                a(j+3) = abs(a(j+3))
                a(j+4) = a(j+4)+pi
                a(j+5) = a(j+5)-pi
            endif
            if (hkl.eq.0) a(j+4) = modulo(a(j+4),2.d0*pi)
            a(j+5) = modulo(a(j+5),2.d0*pi)
        enddo
    endif
    packed = 0.d0
    packed_size = 6*npl+2*ndset+2
    packed(1:6*npl+ndset) = a(1:6*npl+ndset)
    packed(packed_size-1:packed_size) = a(ma-1:ma)
    call RVKEP_kepamo(x, packed, y, y_pl, scratch, packed_size, ts, hkl)
    dyda = 0.d0
    dyda(1:6*npl) = scratch(1:6*npl)
    dyda(6*npl+ts) = 1.d0
    dyda(ma-1:ma) = [x, x*x]
    if (gr_flag.eq.0) return

    ! GR depends on P, e and the inferred mass: include that dependence in LM.
    do i = 1, 6*npl
        step = 1.d-5*max(abs(packed(i)),1.d0)
        trial = packed
        upper_value = packed(i)+step
        lower_value = packed(i)-step
        if (rv_constraints_active) then
            upper_value = min(upper_value,rv_upper(i))
            lower_value = max(lower_value,rv_lower(i))
        endif
        trial(i) = upper_value
        if (.not.rv_valid_orbits(trial,packed_size)) upper_value = packed(i)
        trial(i) = lower_value
        if (.not.rv_valid_orbits(trial,packed_size)) lower_value = packed(i)
        trial(i) = upper_value
        call RVKEP_kepamo(x, trial, yp, parts, scratch, packed_size, ts, hkl)
        trial(i) = lower_value
        call RVKEP_kepamo(x, trial, ym, parts, scratch, packed_size, ts, hkl)
        if (upper_value>lower_value) then
            dyda(i) = (yp-ym)/(upper_value-lower_value)
        else
            dyda(i) = 0.d0
        endif
    enddo
    call MA_J_keplm(a, ma, npl, rv_stellar_mass, mass, axes, hkl, gr_flag)
end subroutine RVKEP_keplm

subroutine RVKEP_dynamoplus (x, a, y, y_pl, dyda, ma, ts, k)
    use rv_optimizer_state, only: rv_stellar_mass
    implicit none
    real(8) :: PI, TWOPI
    parameter (PI = 3.14159265358979d0)
    parameter (TWOPI = 2.0d0 * PI)
    integer :: npl, ndset, idset, ma, i, j, NDSMAX, ts, k
    parameter (NDSMAX = 20)
    integer :: idsmax(NDSMAX), gr_flag
    real(8) :: x, y, a(ma), dyda(ma), y_pl(npl)
    real(8) :: cosw, sinw, capm, cape, cose, sine, cosf, sinf, fac1, fac2, fac3
    real(8) :: orbel_ehybrid, mass(10), axes(10), corr, omega

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    if (gr_flag.ne.0 .and. k.gt.0) then
        call MA_J_cop_fin(a, ma, k, rv_stellar_mass, mass, axes, 0)
    endif
    do j = 1, k
        i = 7 * (j - 1)
        omega = a(4+i)
        if (gr_flag.ne.0) then
            call gr_corr(axes(j), a(3+i), sum(mass(1:j+1)), corr)
            omega = omega+corr*x
        endif
        cosw = cos(omega)
        sinw = sin(omega)

        capm = TWOPI * x / (a(2 + i) * 86400.d0) + a(5 + i)
        capm = dmod(capm, 2.d0 * PI)

        cape = ORBEL_EHYBRID (a(3 + i), capm)
        cose = dcos(cape)
        sine = dsin(cape)

        cosf = (cose - a(3 + i)) / (1.d0 - a(3 + i) * cose)
        sinf = (dsqrt(1.d0 - a(3 + i)**2) * sine) / (1.d0 - a(3 + i) * cose)

        fac1 = cosw * cosf - sinw * sinf + a(3 + i) * cosw

        fac2 = (cosw * sinf + sinw * cosf) / (1.d0 - a(3 + i) * cose)**2
        fac3 = -a(1 + i) * dsqrt(1.d0 - a(3 + i)**2) * fac2

        y_pl(j) = a(1 + i) * fac1
        y = y + a(1 + i) * fac1
        dyda(1 + i) = fac1
        dyda(2 + i) = -TWOPI * fac3 * x / (a(2 + i) * 86400.d0)**2
        dyda(3 + i) = -a(1 + i) * sine * (2.d0 - a(3 + i)**2 - &
                a(3 + i) * cose) * fac2 / dsqrt(1.d0 - a(3 + i)**2)
        dyda(4 + i) = -a(1 + i) * (sinw * cosf + cosw * sinf)
        dyda(5 + i) = fac3
    enddo

    do i = 1, ts - 1
        dyda(7 * npl + i) = 0.d0
    enddo

!    write(*,*) ts, npl
    dyda(7 * npl + ts) = 1.d0

    dyda(7 * npl + ndset + 1) = x
    dyda(7 * npl + ndset + 2) = x * x

    do i = ts + 1, ndset
        dyda(7 * npl + i) = 0.d0
    enddo
    return
end

subroutine split_parameters(a, a_kep, a_dyn, dynamical_planets, k, d)
    implicit none
    integer :: MMAX, NPLMAX, NDSMAX
    parameter (MMAX = 200, NPLMAX = 10, NDSMAX = 20)
    real(8) :: a(MMAX), a_kep(MMAX), a_dyn(MMAX), PI
    parameter (PI = 3.14159265358979d0)
    integer :: dynamical_planets(NPLMAX), i, j, k, d
    integer :: npl, ndset, idset, gr_flag
    integer :: idsmax(NDSMAX)

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    k = 0
    d = 0

    do i = 1, npl
        if (dynamical_planets(i).eq.1.d0) then
            do j = 1, 7
                a_dyn(7 * d + j) = a(7 * (i - 1) + j)
            enddo
            d = d + 1
        else
            do j = 1, 7
                a_kep(7 * k + j) = a(7 * (i - 1) + j)
            enddo
            k = k + 1
        endif
    enddo

    do i = 1, k
        j = 7 * (i - 1)
        a_kep(j + 2) = a_kep(j + 2) / 8.64d4
    enddo
end

subroutine RVKEP_dynamo (t, a, ymod, ymod_pl, ma, ndata, epsil, dt, hkl, &
        dynamical_planets, ts, coplar_inc)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use rv_optimizer_state, only: rv_gr_dynamics, opt_covariance_active, opt_evals, budget_reached
    implicit none
    real(8) :: PI, TWOPI, eps, dt
    parameter (PI = 3.14159265358979d0, eps = 1.d-6)
    parameter (TWOPI = 2.0d0 * PI)
    integer :: npl, ma, i, j, NPLMAX, na, ndset, NDSMAX, ndata
    parameter (NPLMAX = 10, NDSMAX = 20)
    real(8) :: t(ndata), ymod(ndata), ymod_pl(npl,ndata), a(ma)
    real(8) :: mstar, ap(NPLMAX), mass(NPLMAX), epsil, a2(ma)
    real(8) :: xh(NPLMAX), yh(NPLMAX), zh(NPLMAX) 
    real(8) :: vxh(NPLMAX), vyh(NPLMAX), vzh(NPLMAX)
    real(8) :: xj(NPLMAX), yj(NPLMAX), zj(NPLMAX) 
    real(8) :: vxj(NPLMAX), vyj(NPLMAX), vzj(NPLMAX)
    real(8) :: rpl(NPLMAX), rhill(NPLMAX)
    real(8) :: sini(NPLMAX)
    integer :: hkl, idset, nbod, gr_flag, coplar_inc
    integer :: dynamical_planets(npl), k, d, ts(ndata)
    real(8) :: a_kep(ma), a_dyn(ma), ymod_kep(ndata), dyda_kep(ma), packed_ecc

    real(8), allocatable :: kep_planets(:,:), dyn_planets(:,:)

    integer :: idsmax(NDSMAX)

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag
    common mstar, sini

    if (opt_covariance_active) then
        if (budget_reached()) then
            ymod = ieee_value(0.d0, ieee_quiet_nan)
            ymod_pl = ymod(1)
            return
        endif
        opt_evals = opt_evals+1
    endif

    do i = 1, ma
        a2(i) = a(i)
    enddo

    if (hkl.eq.0) then

        do i = 1, npl
            j = 7 * (i - 1)
            !a2(j+2) = 2.d0*PI/(a2(j+2)*8.64d4)
            if (a2(j + 2)<0.d0) then !if P<0, set P>0
                a2(j + 2) = abs(a2(j + 2))
            endif

            if (a2(j + 1)<0.d0) then !if K<0, set K>0 and w = w+PI
                a2(j + 4) = a2(j + 4) + PI
                a2(j + 1) = abs(a2(j + 1))
                if (a2(j + 4)>2.d0 * PI) a2(j + 4) = a2(j + 4) - 2.d0 * PI
            endif
            if (a2(j + 3)<0.d0) then !if e<0, set e>0 and w=w+PI, M0=M0-PI
                a2(j + 3) = abs(a2(j + 3))
                a2(j + 4) = a2(j + 4) + PI
                if (a2(j + 4)>2.d0 * PI) a2(j + 4) = a2(j + 4) - 2.d0 * PI
                a2(j + 5) = a2(j + 5) - PI
                if (a2(j + 5)<0.d0) a2(j + 5) = a2(j + 5) + 2.d0 * PI
            endif

            if(a2(j + 3)>=1.d0) then !if e>=1 set it to 0.99 to prevent errors
                a2(j + 3) = 0.99d0
            endif
            if (a2(j + 4)<0.d0) a2(j + 4) = dmod(a2(j + 4) + 2.d0 * PI, 2.d0 * PI)
            if (a2(j + 5)<0.d0) a2(j + 5) = dmod(a2(j + 5) + 2.d0 * PI, 2.d0 * PI)
            if (a2(j + 4)>2.d0 * PI) a2(j + 4) = dmod(a2(j + 4), 2.d0 * PI)
            if (a2(j + 5)>2.d0 * PI) a2(j + 5) = dmod(a2(j + 5), 2.d0 * PI)
            if (a2(j + 6)<0.d0) a2(j + 6) = dmod(a2(j + 6) + 2.d0 * PI, 2.d0 * PI)
            if (a2(j + 7)<0.d0) a2(j + 7) = dmod(a2(j + 7) + 2.d0 * PI, 2.d0 * PI)
            if (a2(j + 6)>2.d0 * PI) a2(j + 6) = dmod(a2(j + 6), 2.d0 * PI)
            if (a2(j + 7)>2.d0 * PI) a2(j + 7) = dmod(a2(j + 7), 2.d0 * PI)
        enddo
    else
        do i = 1, npl
            j = 7 * (i - 1)
            !a2(j+2) = 2.d0*PI/(a2(j+2)*8.64d4)
            if (a2(j + 2)<0.d0) then  ! if P<0, set P>0
                a2(j + 2) = abs(a2(j + 2))
            endif

            if (a2(j + 1)<0.d0) then !if K<0, set K>0 and w = w+PI
                a2(j + 4) = -1.d0 * a2(j + 4) !which is h = -h, k = -k
                a2(j + 3) = -1.d0 * a2(j + 3)
                a2(j + 5) = a2(j + 5) + PI
                a2(j + 1) = abs(a2(j + 1))
            endif

            if (a2(j + 5)<0.d0) a2(j + 5) = dmod(a2(j + 5) + 2.d0 * PI, 2.d0 * PI)
            if (a2(j + 6)<0.d0) a2(j + 6) = dmod(a2(j + 6) + 2.d0 * PI, 2.d0 * PI)
            if (a2(j + 7)<0.d0) a2(j + 7) = dmod(a2(j + 7) + 2.d0 * PI, 2.d0 * PI)
            if (a2(j + 5)>2.d0 * PI) a2(j + 5) = dmod(a2(j + 5), 2.d0 * PI)
            if (a2(j + 6)>2.d0 * PI) a2(j + 6) = dmod(a2(j + 6), 2.d0 * PI)
            if (a2(j + 7)>2.d0 * PI) a2(j + 7) = dmod(a2(j + 7), 2.d0 * PI)
        enddo
    endif

    if (coplar_inc.ne.0) then
        do i = 2, npl
            j = 7 * (i - 1)
            a2(j + 6) = a2(6)
        enddo
    endif


    ymod(:) = 0.d0
    ymod_kep(:) = 0.d0
    ymod_pl(:,:) = 0.d0

    if (npl.ne.0) then
        call split_parameters(a2, a_kep, a_dyn, dynamical_planets, k, d)
        if (hkl.ne.0) then
            do i = 0, k-1
                j = 7*i
                packed_ecc = sqrt(a_kep(j+3)**2 + a_kep(j+4)**2)
                a_kep(j+4) = atan2(a_kep(j+3), a_kep(j+4))
                a_kep(j+3) = packed_ecc
                a_kep(j+5) = a_kep(j+5) - a_kep(j+4)
            enddo
        endif

        ! Separate packed buffers are essential: the integrator uses a
        ! (d,ndata) array, whereas the returned columns have shape (npl,ndata).
        ! Passing the latter directly changes the column stride when d<npl.
        allocate(kep_planets(npl,ndata), dyn_planets(d,ndata))
        kep_planets = 0.d0
        dyn_planets = 0.d0

        nbod = d + 1
        na = 7 * d

        do i = 1, ndata !initialize ymod
            call RVKEP_dynamoplus(t(i), a_kep, ymod_kep(i), kep_planets(:,i), &
                dyda_kep, ma, ts(i), k)
        enddo


        !get ymod first
        if(d.ne.0) then
            call MA_J_cop_fin (a_dyn, na, d, mstar, mass, ap, hkl)
            call GENINIT_J3_ewcop (nbod, ap, a_dyn, &
                    mass, xj, yj, zj, vxj, vyj, vzj, rpl, rhill, hkl)
            call coord_j2h(nbod, mass, xj, yj, zj, vxj, vyj, vzj, &
                    xh, yh, zh, vxh, vyh, vzh)
            rv_gr_dynamics = gr_flag.ne.0
            call integrate_cop_fin(ymod, dyn_planets, t, nbod, ndata, mass, &
                    xh, yh, zh, vxh, vyh, vzh, epsil, dt)
            rv_gr_dynamics = .false.
        endif

        ! Restore original period-sorted planet order after splitting subsets.
        k = 0
        d = 0
        do j = 1, npl
            if (dynamical_planets(j).eq.1) then
                d = d + 1
                ymod_pl(j,:) = dyn_planets(d,:)
            else
                k = k + 1
                ymod_pl(j,:) = kep_planets(k,:)
            endif
        enddo
        deallocate(kep_planets, dyn_planets)
    endif

    do i = 1, ndata
        ymod(i) = ymod(i) + ymod_kep(i)
    enddo
    return
end

! LM evaluates the same mixed model as Simplex, including its Jacobian.
subroutine RVKEP_ewcop_fin(t, a, ymod, ymod_pl, dyda, ma, ndata, epsil, &
        deltat, hkl, coplar_inc, dynamical_planets, ia)
    use rv_optimizer_state
    implicit none
    integer :: ma, ndata, hkl, coplar_inc, npl, ndset, idset, gr_flag
    integer :: ia(ma)
    integer :: idsmax(20), dynamical_planets(npl), ts(ndata), i, kind
    real(8) :: t(ndata), a(ma), ymod(ndata), ymod_pl(npl,ndata)
    real(8) :: dyda(ndata,200), epsil, deltat, step, trial(ma)
    real(8) :: yp(ndata), ym(ndata), scratch(npl,ndata), upper_value, lower_value
    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    ! Dataset offsets and trends are added analytically by MRQCOF_dynlm.
    ts = 1
    dyda = 0.d0
    call RVKEP_dynamo(t, a, ymod, ymod_pl, ma, ndata, epsil, deltat, &
            hkl, dynamical_planets, ts, coplar_inc)
    do i = 1, 7*npl
        if (ia(i).eq.0) cycle
        kind = mod(i-1,7)+1
        select case(kind)
        case(1) ! velocity amplitude, m/s
            step = 1.d-5 * max(abs(a(i)), 1.d0)
        case(2) ! period, seconds
            step = 1.d-5 * max(abs(a(i)), 1.d0)
        case default ! eccentricity, h/k, or angles in radians
            step = 1.d-5
        end select
        step=step*rvopt(8)
        trial = a
        upper_value = a(i)+step
        lower_value = a(i)-step
        if (rv_constraints_active) then
            upper_value = min(upper_value,rv_upper(i))
            lower_value = max(lower_value,rv_lower(i))
        endif
        trial(i) = upper_value
        if (.not.rv_valid_orbits(trial,ma)) upper_value = a(i)
        trial(i) = lower_value
        if (.not.rv_valid_orbits(trial,ma)) lower_value = a(i)
        trial(i) = upper_value
        call RVKEP_dynamo(t, trial, yp, scratch, ma, ndata, epsil, deltat, &
                hkl, dynamical_planets, ts, coplar_inc)
        trial = a
        trial(i) = lower_value
        call RVKEP_dynamo(t, trial, ym, scratch, ma, ndata, epsil, deltat, &
                hkl, dynamical_planets, ts, coplar_inc)
        if (upper_value>lower_value) then
            dyda(:,i) = (yp-ym)/(upper_value-lower_value)
        endif
    enddo
end

subroutine RVKEP_ewcop_all (t, a, ymod, ymod_pl, dyda, ma, ndata, epsil, &
        deltat, hkl, coplar_inc)
    use rv_optimizer_state
    implicit none
    real(8) :: PI, TWOPI, eps, epsil, deltat
    parameter (PI = 3.14159265358979d0, eps = 1.d-6)
    parameter (TWOPI = 2.0d0 * PI)
    integer :: npl, ma, i, j, NPLMAX, MMAX, na, ndset, NDSMAX, idset, ndata, nbod
    parameter (NPLMAX = 10, NDSMAX = 20, MMAX = 200)
    real(8) :: t(ndata), ymod(ndata), ymod_pl(npl,ndata)
    real(8) :: a(ma), dyda(ndata, MMAX)
    real(8) :: mstar, ap(NPLMAX), mass(NPLMAX)
    real(8) :: xh(NPLMAX), yh(NPLMAX), zh(NPLMAX)
    real(8) :: vxh(NPLMAX), vyh(NPLMAX), vzh(NPLMAX)
    real(8) :: xj(NPLMAX), yj(NPLMAX), zj(NPLMAX) 
    real(8) :: vxj(NPLMAX), vyj(NPLMAX), vzj(NPLMAX)
    real(8) :: rpl(NPLMAX), rhill(NPLMAX)
    real(8) :: ah(ma), ahh(ma), ymodhb(ndata), ymodha(ndata)
    real(8) :: ymodha_pl(npl,ndata), ymodhb_pl(npl,ndata)
    real(8) :: sini, factor
    integer :: idsmax(NDSMAX), hkl, gr_flag, coplar_inc

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag
    common mstar, sini

    nbod = npl + 1
    na = 7 * npl

    if (hkl.eq.0) then

        do i = 1, npl
            j = 7 * (i - 1)
            !a2(j+2) = 2.d0*PI/(a2(j+2)*8.64d4)
            if (a(j + 2)<0.d0) then  ! if P<0, set P>0
                a(j + 2) = abs(a(j + 2))
            endif

            if (a(j + 1)<0.d0) then !if K<0, set K>0 and w = w+PI
                a(j + 4) = a(j + 4) + PI
                a(j + 1) = abs(a(j + 1))
                if (a(j + 4)>2.d0 * PI) a(j + 4) = a(j + 4) - 2.d0 * PI
            endif
            if (a(j + 3)<0.d0) then !if e<0, set e>0 and w=w+PI, M0=M0-PI
                a(j + 3) = abs(a(j + 3))
                a(j + 4) = a(j + 4) + PI
                if (a(j + 4)>2.d0 * PI) a(j + 4) = a(j + 4) - 2.d0 * PI
                a(j + 5) = a(j + 5) - PI
                if (a(j + 5)<0.d0) a(j + 5) = a(j + 5) + 2.d0 * PI
            endif

            if(a(j + 3)>=1.d0) then !if e>=1 set it to 0.99 to prevent errors
                a(j + 3) = 0.99d0
            endif
            if (a(j + 4)<0.d0) a(j + 4) = dmod(a(j + 4) + 2.d0 * PI, 2.d0 * PI)
            if (a(j + 5)<0.d0) a(j + 5) = dmod(a(j + 5) + 2.d0 * PI, 2.d0 * PI)
            if (a(j + 4)>2.d0 * PI) a(j + 4) = dmod(a(j + 4), 2.d0 * PI)
            if (a(j + 5)>2.d0 * PI) a(j + 5) = dmod(a(j + 5), 2.d0 * PI)
            if (a(j + 6)<0.d0) a(j + 6) = dmod(a(j + 6) + 2.d0 * PI, 2.d0 * PI)
            if (a(j + 7)<0.d0) a(j + 7) = dmod(a(j + 7) + 2.d0 * PI, 2.d0 * PI)
            if (a(j + 6)>2.d0 * PI) a(j + 6) = dmod(a(j + 6), 2.d0 * PI)
            if (a(j + 7)>2.d0 * PI) a(j + 7) = dmod(a(j + 7), 2.d0 * PI)
        enddo
    else
        do i = 1, npl
            j = 7 * (i - 1)
            !a(j+2) = 2.d0*PI/(a(j+2)*8.64d4)
            if (a(j + 2)<0.d0) then  ! if P<0, set P>0
                a(j + 2) = abs(a(j + 2))
            endif

            if (a(j + 1)<0.d0) then !if K<0, set K>0 and w = w+PI
                a(j + 4) = -1.d0 * a(j + 4) !which is h = -h, k = -k
                a(j + 3) = -1.d0 * a(j + 3)
                a(j + 5) = a(j + 5) + PI
                a(j + 1) = abs(a(j + 1))
            endif

            if (a(j + 5)<0.d0) a(j + 5) = dmod(a(j + 5) + 2.d0 * PI, 2.d0 * PI)
            if (a(j + 6)<0.d0) a(j + 6) = dmod(a(j + 6) + 2.d0 * PI, 2.d0 * PI)
            if (a(j + 7)<0.d0) a(j + 7) = dmod(a(j + 7) + 2.d0 * PI, 2.d0 * PI)
            if (a(j + 5)>2.d0 * PI) a(j + 5) = dmod(a(j + 5), 2.d0 * PI)
            if (a(j + 6)>2.d0 * PI) a(j + 6) = dmod(a(j + 6), 2.d0 * PI)
            if (a(j + 7)>2.d0 * PI) a(j + 7) = dmod(a(j + 7), 2.d0 * PI)
        enddo
    endif

    if (coplar_inc.ne.0) then
        do i = 2, npl
             j = 7 * (i - 1)
             a(j + 6) = a(6)
        enddo
    endif
     

    if (npl.ne.0) then
        !get ymod first
        call MA_J_cop_fin (a, ma, npl, mstar, mass, ap, hkl)

        call GENINIT_J3_ewcop (nbod, ap, a, &
                mass, xj, yj, zj, vxj, vyj, vzj, rpl, rhill, hkl)

        call coord_j2h(nbod, mass, xj, yj, zj, vxj, vyj, vzj, &
                xh, yh, zh, vxh, vyh, vzh)

        do i = 1, ndata !initialize ymod
            ymod(i) = 0.0
        enddo

        call integrate_cop_fin(ymod, ymod_pl, t, nbod, ndata, mass, &
                xh, yh, zh, vxh, vyh, vzh, epsil, deltat)

        do i = 1, ma
            do j = 1, ndata
                dyda(j, i) = 0.0
            enddo
        enddo

        factor = rvopt(8)

        do i = 0, npl - 1
            ahh(7 * i + 1) = 0.05d0 * factor
            ahh(7 * i + 2) = 8640d0 * factor
            ahh(7 * i + 3) = 0.0001d0 * factor
            ahh(7 * i + 4) = 0.01d0 * factor
            ahh(7 * i + 5) = 0.01d0 * factor
            ahh(7 * i + 6) = 0.01d0 * factor
            ahh(7 * i + 7) = 0.01d0 * factor
            !ahh(7*npl + ndset + 1) = 0.02d0*factor
        enddo
        !calculate dyda
        do i = 1, na

            do j = 1, na
                ah(j) = a(j)
            enddo

            ! get ah of back
            if (mod(i, 7).ne.44) then
                ah(i) = a(i) - ahh(i)

                call MA_J_cop_fin (ah, ma, npl, mstar, mass, ap, hkl)
                call GENINIT_J3_ewcop (nbod, ap, ah, &
                        mass, xj, yj, zj, vxj, vyj, vzj, rpl, rhill, hkl)
                call coord_j2h(nbod, mass, xj, yj, zj, vxj, vyj, vzj, &
                        xh, yh, zh, vxh, vyh, vzh)
                call integrate_cop_fin(ymodhb, ymodhb_pl,t, nbod, ndata, mass, &
                        xh, yh, zh, vxh, vyh, vzh, epsil, deltat)
                !get ah of ahead
                ah(i) = a(i) + ahh(i)

                call MA_J_cop_fin (ah, ma, npl, mstar, mass, ap, hkl)
                call GENINIT_J3_ewcop (nbod, ap, ah, &
                        mass, xj, yj, zj, vxj, vyj, vzj, rpl, rhill, hkl)
                call coord_j2h(nbod, mass, xj, yj, zj, vxj, vyj, vzj, &
                        xh, yh, zh, vxh, vyh, vzh)
                call integrate_cop_fin(ymodha, ymodha_pl,t, nbod, ndata, mass, &
                        xh, yh, zh, vxh, vyh, vzh, epsil, deltat)
                !calculate the ith dyda
                do j = 1, ndata
                    dyda(j, i) = (ymodha(j) - ymodhb(j)) / (2.d0 * ahh(i))
                enddo
            else
                ah(i) = a(i) - ahh(i)
                !ah(i) = dmod(a(i) - ahh(i),  0.0d0 )
                !if (ah(j+6)<=0.d0) ah(j+6) = dmod(ah(j+6) + PI,  PI )
                !if (ah(j+6)>=PI)   ah(j+6) = dmod(ah(j+6) +0.00001,  PI)

                call MA_J_cop_fin (ah, ma, npl, mstar, mass, ap, hkl)
                call GENINIT_J3_ewcop (nbod, ap, ah, &
                        mass, xj, yj, zj, vxj, vyj, vzj, rpl, rhill, hkl)
                call coord_j2h(nbod, mass, xj, yj, zj, vxj, vyj, vzj, &
                        xh, yh, zh, vxh, vyh, vzh)
                call integrate_cop_fin(ymodhb, ymodhb_pl,t, nbod, ndata, mass, &
                        xh, yh, zh, vxh, vyh, vzh, epsil, deltat)
                !get ah of ahead
                ah(i) = a(i) + ahh(i)
                !ah(i) = dmod(a(i) + ahh(i),  PI )
                call MA_J_cop_fin (ah, ma, npl, mstar, mass, ap, hkl)
                call GENINIT_J3_ewcop (nbod, ap, ah, &
                        mass, xj, yj, zj, vxj, vyj, vzj, rpl, rhill, hkl)
                call coord_j2h(nbod, mass, xj, yj, zj, vxj, vyj, vzj, &
                        xh, yh, zh, vxh, vyh, vzh)
                call integrate_cop_fin(ymodha,ymodha_pl, t, nbod, ndata, mass, &
                        xh, yh, zh, vxh, vyh, vzh, epsil, deltat)
                !calculate the ith dyda
                do j = 1, ndata
                    dyda(j, i) = (ymodha(j) - ymodhb(j)) / (2.d0 * ahh(i))
                enddo
            endif
        enddo
    endif
    return
end

subroutine MA_J_keplm (a, ma, npl, m0, mass, ap, hkl, gr_flag)
    implicit none
    real(8) :: m0, PI, TWOPI, THIRD, GMSUN, dm, MSUN
    integer :: npl, ma, i, j, NPLMAX, hkl, gr_flag
    parameter (NPLMAX = 10)
    real(8) :: mm(NPLMAX), ecc, corr
    real(8) :: a(ma), mass(NPLMAX), ap(NPLMAX), mpold(NPLMAX), mtotal
    parameter (THIRD = 1.d0 / 3.d0)
    parameter (PI = 3.14159265358979d0, TWOPI = 2.d0 * PI)
    parameter (GMSUN = 1.32712440018d20, MSUN = 1.32712440018d20)

    !*******G is set to be unit, and s, m, kg as unit of time, length and mass expectively.

    do j = 1, npl
        i = 6 * (j - 1)
        mm(j) = 2.d0 * PI / (a(i + 2) * 8.64d4)
    enddo

    do i = 0, npl - 1
        if (hkl.eq.0) then
            ecc = a(6 * i + 3)
        else
            ecc = dsqrt(a(6 * i + 3)**2 + a(6 * i + 4)**2) !only for h, k
        endif

        mass(1) = m0
        mpold(i + 1) = 0.d0
        1010      continue
        if (i.eq.0) then
            mtotal = m0
            mass(i + 2) = abs(a(6 * i + 1)) * (TWOPI / mm(i + 1) * (m0 + mpold(i + 1))**2 / &
                    (TWOPI * GMSUN))**THIRD * &
                    dsqrt(1.d0 - ecc**2)
        else
            mtotal = m0
            do j = 0, i - 1
                mtotal = mtotal + mass(j + 2)
            enddo
            mass(i + 2) = abs(a(6 * i + 1)) * (TWOPI / mm(i + 1) * (mtotal&
                    + mpold(i + 1))**2 / (TWOPI * GMSUN))**THIRD * &
                    dsqrt(1.d0 - ecc**2)
        endif

        dm = dabs(mass(i + 2) - mpold(i + 1)) / mass(i + 2)
        mpold(i + 1) = mass(i + 2)
        if (dm>0) goto 1010

        ap(i + 1) = (GMSUN * (mtotal + mass(i + 2)) * (1.d0 / mm(i + 1))&
                **2)**THIRD
    enddo

    do i = 1, npl + 1
        mass(i) = mass(i) * MSUN
    enddo

    if(gr_flag.ne.0) then
        do i = 1, npl
            j = 6 * (i - 1)
            if (hkl.eq.0) then
                ecc = a(j + 3)
            else
                ecc = sqrt(a(j + 3)**2 + a(j + 4)**2)
            endif
            ! Jacobi elements use the total enclosed gravitational mass.
            call gr_corr(ap(i), ecc, sum(mass(1:i+1)), corr)
            a(j + 6) = corr * 365.25d0 * 86400.d0
        enddo
    endif
    return
end

! MA_J calculates the actual masses and Jacobi semimajor axes of a two-planet
! system for assumed sin(i) using the parameters P, K and e from a
! two-Kepler fit.
subroutine MA_J_cop_fin (a, ma, npl, m0, mass, ap, hkl)
    implicit none
    real(8) :: m0, PI, TWOPI, THIRD, GMSUN, dm, MSUN, ecc
    integer :: npl, ma, i, j, NPLMAX, hkl
    parameter (NPLMAX = 10)
    real(8) :: a(ma), mass(NPLMAX), ap(NPLMAX), mpold(NPLMAX), mtotal
    parameter (THIRD = 1.d0 / 3.d0)
    parameter (PI = 3.14159265358979d0, TWOPI = 2.d0 * PI)
    parameter (GMSUN = 1.32712440018d20, MSUN = 1.32712440018d20)

    !*******G is set to be unit, and s, m, kg as unit of time, length and mass expectively.

    do i = 0, npl - 1
        if (hkl.eq.0) then
            ecc = a(7 * i + 3)
        else
            ecc = dsqrt(a(7 * i + 3)**2 + a(7 * i + 4)**2) !only for h, k
        endif

        mass(1) = m0
        mpold(i + 1) = 0.d0
        101        continue
        if (i.eq.0) then
            mtotal = m0
            mass(i + 2) = dabs(a(7 * i + 1)) * (a(7 * i + 2) * (m0 + mpold(i + 1))**2 / &
                    (TWOPI * GMSUN))**THIRD * dsqrt(1.d0 - ecc**2)&
                    / dabs(dsin(a(7 * i + 6)))
        else
            mtotal = m0
            do j = 0, i - 1
                mtotal = mtotal + mass(j + 2)
            enddo
            mass(i + 2) = dabs(a(7 * i + 1)) * (a(7 * i + 2) * (mtotal&
                    + mpold(i + 1))**2 / (TWOPI * GMSUN))**THIRD&
                    * dsqrt(1.d0 - ecc**2) / dabs(dsin(a(7 * i + 6)))
        endif

        dm = dabs(mass(i + 2) - mpold(i + 1)) / mass(i + 2)
        mpold(i + 1) = mass(i + 2)
        if (dm>0) goto 101

        ap(i + 1) = (GMSUN * (mtotal + mass(i + 2)) * &
                (a(7 * i + 2) / TWOPI)**2)**THIRD
    enddo

    do i = 1, npl + 1
        mass(i) = mass(i) * MSUN
    enddo
    return
end

! GENINIT_J3 reads Jacobi orbital elements of nbod planets and generates
! initial position and velocity in Jacobi coords.
! This version outputs rpl and rhill.
! Last modified by Man Hoi Lee, Aug 16, 2003.
subroutine GENINIT_J3_ewcop (nbod, ap, a, &
        mass, xj, yj, zj, vxj, vyj, vzj, rpl, rhill, hkl)
    implicit none                
    real(8) :: SMASSYR, MSUN, PI, eps, THIRD
    parameter (PI = 3.14159265358979d0, eps = 1.d-7)
    parameter (SMASSYR = 4.d0 * PI * PI)
    parameter (MSUN = 1.32712440018d20)
    parameter (THIRD = 1.d0 / 3.d0)

    integer ::  nbod, NPLMAX, i, j, hkl
    parameter (NPLMAX = 10)
    real(8) :: mass(NPLMAX), ecc
    real(8) :: xj(NPLMAX), yj(NPLMAX), zj(NPLMAX)
    real(8) :: vxj(NPLMAX), vyj(NPLMAX), vzj(NPLMAX)
    real(8) :: rpl(NPLMAX), rhill(NPLMAX)
    real(8) :: frho3, ap(NPLMAX), a(7 * (nbod - 1))
    real(8) :: gm, inc, capom, omega, capm
    integer ::  ialpha

    ! SET F/RHO^(1/3) FOR RADIUS (RHO IN G/CM^3) TO 1.D0 FOR NOW.
    frho3 = 1.d0

    xj(1) = 0.d0
    yj(1) = 0.d0
    zj(1) = 0.d0
    vxj(1) = 0.d0
    vyj(1) = 0.d0
    vzj(1) = 0.d0

    ialpha = -1
    inc = 0.d0
    capom = 0.d0
    gm = mass(1)

    do i = 2, nbod
        j = 7 * (i - 2)
        if (hkl.eq.0) then
            ecc = a(j + 3)
            omega = a(j + 4)
            capm = a(j + 5)
        else
            ecc = dsqrt(a(j + 3)**2 + a(j + 4)**2)
            omega = datan2(a(j + 3), a(j + 4))
            if (omega<0.d0) omega = dmod(omega + 2.d0 * PI, 2.d0 * PI)
            if (omega>2.d0 * PI) omega = dmod(omega, 2.d0 * PI)

            capm = a(j + 5) - omega

            if (capm<0.d0) capm = dmod(capm + 2.d0 * PI, 2.d0 * PI)
            if (capm>2.d0 * PI) capm = dmod(capm, 2.d0 * PI)
        endif

        gm = gm + mass(i)
        rpl(i) = frho3 * (1.5d0 * mass(i) / 2.d0 * PI)**THIRD
        rhill(i) = ap(i - 1) * (mass(i) / (3.d0 * mass(1)))**THIRD

        call ORBEL_EL2XV (gm, ialpha, ap(i - 1), ecc, a(j + 6), a(j + 7), &
                omega, capm, xj(i), yj(i), zj(i), vxj(i), vyj(i), vzj(i))
        !write(*,*) gm
        !write(*,*) xj(i), yj(i), zj(i), vxj(i), vyj(i), vzj(i)        

    enddo
    return
end

subroutine integrate_cop_fin(ymod, ymod_pl, t, nbod, ndata, mass, &
        xh, yh, zh, vxh, vyh, vzh, eps, dt)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    include 'rvmod.inc'

    integer :: nbod, ndata, i, j, k, left, middle, right, width
    integer :: first, last, stride, pass, row, previous
    integer :: order(ndata), work(ndata)
    real(8) :: mass(NPLMAX), xh(NPLMAX), yh(NPLMAX), zh(NPLMAX)
    real(8) :: vxh(NPLMAX), vyh(NPLMAX), vzh(NPLMAX)
    real(8) :: initial(6,nbod), t(ndata), ymod(ndata), ymod_pl(nbod-1,ndata)
    real(8) :: eps, dt, time, target, h, remaining, mtotal

    ymod = 0.d0
    ymod_pl = 0.d0
    if (ndata == 0) return
    initial(1,:) = xh(1:nbod)
    initial(2,:) = yh(1:nbod)
    initial(3,:) = zh(1:nbod)
    initial(4,:) = vxh(1:nbod)
    initial(5,:) = vyh(1:nbod)
    initial(6,:) = vzh(1:nbod)
    mtotal = sum(mass(1:nbod))

    if (.not.all(ieee_is_finite(initial)) .or. .not.all(ieee_is_finite(mass(1:nbod)))) goto 900
    if (.not.all(ieee_is_finite(t)) .or. .not.all(ieee_is_finite([dt, eps]))) goto 900
    if (eps <= 0.d0 .or. mtotal <= 0.d0) goto 900

    ! Stable merge sort of row indices: accept arbitrary input order without
    ! changing observation rows, and avoid a quadratic scan at every step.
    order = [(i, i=1,ndata)]
    width = 1
    do while (width < ndata)
        do left = 1, ndata, 2*width
            middle = min(left + width, ndata + 1)
            right = min(left + 2*width - 1, ndata)
            i = left
            j = middle
            do k = left, right
                if (i >= middle) then
                    work(k) = order(j)
                    j = j + 1
                elseif (j > right) then
                    work(k) = order(i)
                    i = i + 1
                elseif (t(order(i)) <= t(order(j))) then
                    work(k) = order(i)
                    i = i + 1
                else
                    work(k) = order(j)
                    j = j + 1
                endif
            enddo
        enddo
        order = work
        width = 2*width
    enddo

    ! Negative times run outward from the epoch in reverse sorted order.
    ! Reset the epoch state before the independent forward pass.
    do pass = 1, 2
        xh(1:nbod) = initial(1,:)
        yh(1:nbod) = initial(2,:)
        zh(1:nbod) = initial(3,:)
        vxh(1:nbod) = initial(4,:)
        vyh(1:nbod) = initial(5,:)
        vzh(1:nbod) = initial(6,:)
        time = 0.d0
        previous = 0
        if (pass == 1) then
            first = ndata
            last = 1
            stride = -1
        else
            first = 1
            last = ndata
            stride = 1
        endif
        do k = first, last, stride
            row = order(k)
            target = t(row)
            if (pass == 1 .and. target >= 0.d0) cycle
            if (pass == 2 .and. target < 0.d0) cycle
            if (previous /= 0) then
                if (target == t(previous)) then
                    ymod(row) = ymod(previous)
                    ymod_pl(:,row) = ymod_pl(:,previous)
                    cycle
                endif
            endif
            do while (time /= target)
                remaining = target - time
                h = sign(min(abs(dt), abs(remaining)), remaining)
                ! A zero step size means advance directly to the target.
                if (h == 0.d0) h = remaining
                call bs_step2(nbod, mass, 0.d0, 0.d0, &
                        xh, yh, zh, vxh, vyh, vzh, h, eps)
                if (.not.all(ieee_is_finite(vzh(1:nbod)))) goto 900
                if (time + h == time) goto 900
                if (abs(h) >= abs(remaining)) then
                    time = target
                else
                    time = time + h
                endif
            enddo
            do i = 2, nbod
                ymod_pl(i-1,row) = mass(i) / mtotal * vzh(i)
            enddo
            ymod(row) = sum(ymod_pl(:,row))
            previous = row
        enddo
    enddo
    return
900 continue
    ymod = ieee_value(0.d0, ieee_quiet_nan)
    ymod_pl = ieee_value(0.d0, ieee_quiet_nan)
end

subroutine bs_step2(nbod, mass, j2rp2, j4rp4, &
        xh, yh, zh, vxh, vyh, vzh, dt, eps)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    include 'rvmod.inc'
    include 'bs.inc'

    !...  Inputs Only:
    integer ::  nbod
    real(8) :: mass(nbod), dt, j2rp2, j4rp4

    !...  Inputs and Outputs:
    real(8) :: xh(nbod), yh(nbod), zh(nbod)
    real(8) :: vxh(nbod), vyh(nbod), vzh(nbod)

    !...  Internals
    integer ::  i, ntpi
    real(8) :: xb(NPLMAX), yb(NPLMAX), zb(NPLMAX), eps
    real(8) :: vxb(NPLMAX), vyb(NPLMAX), vzb(NPLMAX)
    real(8) :: ybs(6, (NTPMAX + NPLMAX)), tfake, dttmp, msys, previous

    !...  Executable code

    !...  set things up if this is the initial call
    !...  Convert to barycentric coords

    call coord_h2b(nbod, mass, xh, yh, zh, vxh, vyh, vzh, &
            xb, yb, zb, vxb, vyb, vzb, msys)

    !call coord_h2b_tp(ntp,xht,yht,zht,vxht,vyht,vzht, &
    !     xb(1),yb(1),zb(1),vxb(1),vyb(1),vzb(1), &
    !     xbt,ybt,zbt,vxbt,vybt,vzbt)

    !...  copy to the big array
    do i = 1, nbod
        ybs(1, i) = xb(i)
        ybs(2, i) = yb(i)
        ybs(3, i) = zb(i)
        ybs(4, i) = vxb(i)
        ybs(5, i) = vyb(i)
        ybs(6, i) = vzb(i)
    enddo

    ntpi = 0

    tfake = 0.0d0
    dttmp = dt

    do while(abs(tfake - dt) > 1.0e-7 * abs(dt))
        previous = tfake
        call bs_int_pl(nbod, ntpi, mass, j2rp2, j4rp4, &
                tfake, dttmp, ybs, eps)
        if (.not.ieee_is_finite(tfake) .or. tfake == previous .or. &
                .not.all(ieee_is_finite(ybs(:,1:nbod)))) then
            xh = ieee_value(0.d0, ieee_quiet_nan)
            yh = xh
            zh = xh
            vxh = xh
            vyh = xh
            vzh = xh
            return
        endif
        dttmp = dt - tfake
    enddo

    !...  put things back
    do i = 1, nbod
        xb(i) = ybs(1, i)
        yb(i) = ybs(2, i)
        zb(i) = ybs(3, i)
        vxb(i) = ybs(4, i)
        vyb(i) = ybs(5, i)
        vzb(i) = ybs(6, i)
    enddo

    !...  Convert back to helio. coords at the end of the step
    call coord_b2h(nbod, xb, yb, zb, vxb, vyb, vzb, &
            xh, yh, zh, vxh, vyh, vzh)
    return
end

! MRQMIN attempts to reduce the chi^2 of a fit by the Levenberg-Marquardt
! method. It uses COVSRT, GAUSSJ, and MRQCOF.
! From Numerical Recipes.
subroutine MRQMIN_dynamo (x, y, sig, ndata, a, ia, ma, ts, covar, alpha, &
        nca, chisq, funcs, alamda, loglik, jitt, hkl)
    use rv_optimizer_state
    implicit none
    logical :: step_valid
    integer :: rv_status
    common /RVERROR/ rv_status
    integer ::  ma, nca, ndata, ia(ma), MMAX, NDSMAX 
    integer ::  ts(ndata)    
    real(8) :: alamda, chisq, a(ma), alpha(nca, nca), covar(nca, nca), &
            sig(ndata), x(ndata), y(ndata), loglik
    external funcs
    parameter (MMAX = 200, NDSMAX = 20)
    integer ::  j, k, l, mfit, hkl
    real(8) :: ochisq, atry(MMAX), beta(MMAX), da(MMAX), jitt(NDSMAX)
    save ochisq, atry, beta, da, mfit

    ! Initialization.
    if (alamda<0.d0) then
        mfit = 0
        do j = 1, ma
            if (ia(j).ne.0) mfit = mfit + 1
        enddo
        alamda = rvopt(7)

        call MRQCOF_dynamo (x, y, sig, ndata, a, ia, ma, ts, &
                alpha, beta, nca, chisq, funcs, loglik, jitt, hkl)

        ochisq = chisq
        do j = 1, ma
            atry(j) = a(j)
        enddo
    endif

    if (.not.opt_active .and. alamda.ne.0.d0) return
    if (alamda.ne.0.d0 .and. budget_reached()) return

    ! Alter linearized fitting matrix by augmenting diagonal elements.
    do j = 1, mfit
        do k = 1, mfit
            covar(j, k) = alpha(j, k)
        enddo
        covar(j, j) = alpha(j, j) * (1.d0 + alamda)
        da(j) = beta(j)
    enddo

    ! Matrix solution.
    if (alamda.eq.0.d0) then
        call rv_covariance_prior(a, ia, ma, covar, mfit, nca)
        call invert_lm_information(covar, mfit, nca, step_valid)
        if (.not.step_valid) then
            call unavailable_covariance(covar, ia, ma)
            return
        endif
    elseif (rv_constraints_active) then
        call rv_bounded_lm_step(covar, da, a, ia, ma, mfit, nca, step_valid)
        if (.not.step_valid) then
            alamda = 10.d0*alamda
            chisq = ochisq
            return
        endif
    else
        call GAUSSJ_dynamo(covar, mfit, nca, da, 1, 1)
    endif
    if (rv_status.ne.0) return

    ! Evaluate covariance matrix once converged.
    if (alamda.eq.0.d0) then
        call COVSRT (covar, nca, ma, ia, mfit)
        call COVSRT (alpha, nca, ma, ia, mfit)
        return
    endif

    j = 0
    do l = 1, ma
        if (ia(l).ne.0) then
            j = j + 1
            atry(l) = a(l) + da(j)
        endif
    enddo

    call rv_canonicalize_signed(atry, ma)
    call MRQCOF_dynamo (x, y, sig, ndata, atry, ia, ma, &
            ts, covar, da, nca, chisq, funcs, loglik, jitt, hkl)

    if (chisq<ochisq) then
        !Accept new solution.
        alamda = 0.1d0 * alamda
        ochisq = chisq
        do j = 1, mfit
            do k = 1, mfit
                alpha(j, k) = covar(j, k)
            enddo
            beta(j) = da(j)
        enddo
        do l = 1, ma
            a(l) = atry(l)
        enddo
    else
        !Increase alamda and return.
        alamda = 10.d0 * alamda
        chisq = ochisq
    endif
    return
end

! MRQMIN attempts to reduce the chi^2 of a fit by the Levenberg-Marquardt
! method. It uses COVSRT, GAUSSJ, and MRQCOF.
! From Numerical Recipes.
subroutine MRQMIN_dynlm (x, ts, y, sig, ndata, a, ia, ma, covar, alpha, &
        nca, chisq, funcs, alamda, loglik, jitt, epsil, deltat, hkl, coplar_inc, &
        dynamical_planets)
    use rv_optimizer_state
    implicit none
    logical :: step_valid
    integer :: rv_status
    common /RVERROR/ rv_status
    integer ::  ma, nca, ndata, ia(ma), MMAX, NDSMAX, ts(ndata)
    parameter (MMAX = 200, NDSMAX = 20)
    integer ::  npl, ndset, idset, idsmax(NDSMAX), hkl, gr_flag
    real(8) :: alamda, chisq, a(ma), alpha(nca, nca), covar(nca, nca), &
            sig(ndata), x(ndata), y(ndata), loglik, jitt(NDSMAX)
    external funcs

    integer ::  j, k, l, mfit, coplar_inc
    real(8) :: ochisq, atry(MMAX), beta(MMAX), da(MMAX), epsil, deltat
    save ochisq, atry, beta, da, mfit

    integer :: dynamical_planets(npl)

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    ! Initialization.
    if (alamda<0.d0) then
        mfit = 0
        do j = 1, ma
            if (ia(j).ne.0) mfit = mfit + 1
        enddo
        alamda = rvopt(7)

        call MRQCOF_dynlm (x, ts, y, sig, ndata, a, ia, ma, alpha, beta, &
                nca, chisq, funcs, loglik, jitt, epsil, deltat, hkl, coplar_inc, &
        dynamical_planets)

        ochisq = chisq

        do j = 1, ma
            atry(j) = a(j)

        enddo
    endif
    if (.not.opt_active .and. alamda.ne.0.d0) return
    if (alamda.ne.0.d0 .and. budget_reached()) return

    ! Alter linearized fitting matrix by augmenting diagonal elements.
    do j = 1, mfit
        do k = 1, mfit
            covar(j, k) = alpha(j, k)
        enddo
        covar(j, j) = alpha(j, j) * (1.d0 + alamda)
        da(j) = beta(j)
    enddo

    ! Matrix solution.
    if (alamda.eq.0.d0) then
        call rv_covariance_prior(a, ia, ma, covar, mfit, nca)
        call invert_lm_information(covar, mfit, nca, step_valid)
        if (.not.step_valid) then
            call unavailable_covariance(covar, ia, ma)
            return
        endif
    elseif (rv_constraints_active) then
        call rv_bounded_lm_step(covar, da, a, ia, ma, mfit, nca, step_valid)
        if (.not.step_valid) then
            alamda = 10.d0*alamda
            chisq = ochisq
            return
        endif
    else
        call GAUSSJ_dynlm(covar, mfit, nca, da, 1, 1)
    endif
    if (rv_status.ne.0) return

    ! Evaluate covariance matrix once converged.
    if (alamda.eq.0.d0) then
        call COVSRT (covar, nca, ma, ia, mfit)
        call COVSRT (alpha, nca, ma, ia, mfit)
        return
    endif

    j = 0
    do l = 1, ma
        if (ia(l).ne.0) then
            j = j + 1
            atry(l) = a(l) + da(j)

        endif
    enddo

    call rv_canonicalize_signed(atry, ma)
    call MRQCOF_dynlm (x, ts, y, sig, ndata, atry, ia, ma, covar, da, &
            nca, chisq, funcs, loglik, jitt, epsil, deltat, hkl, coplar_inc, &
        dynamical_planets)

    if (chisq<ochisq) then
        !Accept new solution.
        alamda = 0.1d0 * alamda
        ochisq = chisq
        do j = 1, mfit
            do k = 1, mfit
                alpha(j, k) = covar(j, k)
            enddo
            beta(j) = da(j)
        enddo
        do l = 1, ma
            a(l) = atry(l)
        enddo
    else
        !Increase alamda and return.
        alamda = 10.d0 * alamda
        chisq = ochisq
    endif
    return
end

! MRQCOF evaluates the linearized fitting matrix alpha, the vector beta,
! and chi^2.
! From Numerical Recipes.
subroutine MRQCOF_dynamo (x, y, sig, ndata, a, ia, ma, ts, alpha, &
        beta, nalp, chisq, funcs, loglik, jitt, hkl)
    use rv_optimizer_state
    implicit none
    real(8) :: penalty, prior_gradient(200), prior_curvature(200)
    logical :: prior_valid
    integer ::  npl, ndset, idset, ma, nalp, ndata, ia(ma), NDSMAX, MMAX
    parameter (NDSMAX = 20, MMAX = 200)
    integer ::  idsmax(NDSMAX), ts(ndata), hkl, gr_flag
    real(8) :: chisq, a(ma), alpha(nalp, nalp), beta(ma), sig(ndata), &
            x(ndata), y(ndata), loglik, TWOPI, jitt(NDSMAX)
    parameter (TWOPI = 2.d0 * 3.14159265358979d0)
    external funcs
    integer ::  mfit, i, j, k, l, m
    real(8) :: dy, sig2i, wt, ymod,ymod_pl(npl), dyda(MMAX)

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    if(budget_reached()) then
        chisq=huge(1.d0)/100.d0;loglik=-chisq
        alpha=0.d0;beta=0.d0;return
    endif
    if (opt_active .or. opt_covariance_active) opt_evals = opt_evals+1
    mfit = 0
    do j = 1, ma
        if (ia(j).ne.0) mfit = mfit + 1
    enddo

    ! Initialize (symmetric) alpha and beta.
    do j = 1, mfit
        do k = 1, j
            alpha(j, k) = 0.d0
        enddo
        beta(j) = 0.d0
    enddo
    chisq = 0.d0
    loglik = 0.d0

    call rv_prior_terms(a, ma, penalty, prior_gradient, prior_curvature, prior_valid)
    if (.not.prior_valid) then
        chisq = huge(1.d0)/100.d0
        loglik = -chisq
        return
    endif

    ! Loop over all data.
    idset = 1
    do i = 1, ndata
        idset = ts(i)
        call FUNCS (x(i), a, ymod, ymod_pl, dyda, ma, idset, hkl)
        sig2i = 1.d0 / (sig(i)**2 + jitt(idset)**2)
        dy = y(i) - ymod
        j = 0

        do l = 1, ma
            if (ia(l).ne.0) then
                j = j + 1
                wt = dyda(l) * sig2i
                k = 0
                do m = 1, l
                    if (ia(m).ne.0) then
                        k = k + 1
                        alpha(j, k) = alpha(j, k) + wt * dyda(m)
                    endif
                enddo
                beta(j) = beta(j) + dy * wt
            endif
        enddo

        !Compute chi^2 and loglik.
        chisq = chisq + dy * dy * sig2i
        loglik = loglik - 0.5 * dy * dy * sig2i - &
                0.5 * dlog(TWOPI * (sig(i)**2 + &
                        jitt(idset)**2))
    enddo
    ! Fill in the symmetric side.
    do j = 2, mfit
        do k = 1, j - 1
            alpha(k, j) = alpha(j, k)
        enddo
    enddo
    call rv_add_prior_matrix(a, ia, ma, chisq, alpha, beta, nalp)
    return
end

! MRQCOF evaluates the linearized fitting matrix alpha, the vector beta,
! and chi^2.
! From Numerical Recipes.
subroutine MRQCOF_dynlm (x, ts, y, sig, ndata, a, ia, ma, alpha, beta, nalp, &
        chisq, funcs, loglik, jitt, epsil, deltat, hkl, coplar_inc, &
        dynamical_planets)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use rv_optimizer_state
    implicit none
    real(8) :: penalty, prior_gradient(200), prior_curvature(200)
    logical :: prior_valid
    integer ::  npl, ndset, idset, ma, nalp, ndata, ia(ma), NDSMAX, MMAX
    parameter (NDSMAX = 20, MMAX = 200)
    integer ::  idsmax(NDSMAX), ts(ndata), hkl
    real(8) :: chisq, a(ma), alpha(nalp, nalp), beta(ma), sig(ndata), &
            x(ndata), y(ndata), loglik, TWOPI, epsil, deltat
    parameter (TWOPI = 2.d0 * 3.14159265358979d0)
    external funcs
    integer ::  mfit, i, j, k, l, m, gr_flag, coplar_inc
    real(8) :: dy, sig2i, wt, ymod(ndata)
    real(8) :: ymod_pl(npl,ndata), dyda(ndata, MMAX), jitt(NDSMAX)

    integer :: dynamical_planets(npl)

    common /DSBLK/ npl, ndset, idsmax, idset, gr_flag

    if(budget_reached()) then
        chisq=huge(1.d0)/100.d0;loglik=-chisq
        alpha=0.d0;beta=0.d0;return
    endif
    if (opt_active .or. opt_covariance_active) opt_evals = opt_evals+1
    mfit = 0
    do j = 1, ma
        if (ia(j).ne.0) mfit = mfit + 1
    enddo

    ! Initialize (symmetric) alpha and beta.
    do j = 1, mfit
        do k = 1, j
            alpha(j, k) = 0.d0
        enddo
        beta(j) = 0.d0
    enddo
    chisq = 0.d0
    loglik = 0.d0

    call rv_prior_terms(a, ma, penalty, prior_gradient, prior_curvature, prior_valid)
    if (.not.prior_valid) then
        chisq = huge(1.d0)/100.d0
        loglik = -chisq
        return
    endif

    ! Loop over all data.
    call FUNCS (x, a, ymod, ymod_pl, dyda, ma, ndata, epsil, deltat, hkl, coplar_inc, dynamical_planets, ia)
    if (.not.all(ieee_is_finite(ymod)) .or. .not.all(ieee_is_finite(dyda(:,1:ma)))) then
        chisq = huge(1.d0)/100.d0
        loglik = -chisq
        alpha = 0.d0
        beta = 0.d0
        return
    endif


    do i = 1, ndata
        idset = ts(i)
        ymod(i) = ymod(i) + a(7 * npl + idset)
        dyda(i, 7 * npl + idset) = 1.d0

        !lin. trend:
        ymod(i) = ymod(i) + a(7 * npl + ndset + 1) * (x(i) / 86400.d0)&
                + a(7 * npl + ndset + 2) * (x(i) / 86400.d0)**2
        dyda(i, 7 * npl + ndset + 1) = (x(i) / 86400.d0)
        dyda(i, 7 * npl + ndset + 2) = (x(i) / 86400.d0)**2

        do j = idset + 1, ndset
            dyda(i, 7 * npl + j) = 0.d0
        enddo
        sig2i = 1.d0 / (sig(i)**2 + jitt(idset)**2)
        dy = y(i) - ymod(i)
        j = 0
        do l = 1, ma
            if (ia(l).ne.0) then
                j = j + 1
                wt = dyda(i, l) * sig2i
                k = 0
                do m = 1, l
                    if (ia(m).ne.0) then
                        k = k + 1
                        alpha(j, k) = alpha(j, k) + wt * dyda(i, m)
                    endif
                enddo
                beta(j) = beta(j) + dy * wt
            endif
        enddo

        chisq = chisq + dy * dy * sig2i
        loglik = loglik - 0.5 * dy * dy * sig2i - &
                0.5 * dlog(TWOPI * (sig(i)**2 + &
                        jitt(idset)**2))
    enddo

    j = 0
    ! Fill in the symmetric side.
    do j = 2, mfit
        do k = 1, j - 1
            alpha(k, j) = alpha(j, k)
        enddo
    enddo
    j = 0
    call rv_add_prior_matrix(a, ia, ma, chisq, alpha, beta, nalp)
    return
end

! GAUSSJ solves linear equation by Gauss-Jordan elimination.
! From Numerical Recipes.
subroutine GAUSSJ_dynamo(a, n, np, b, m, mp)
    implicit none
    integer :: n, np, m, mp
    real(8) :: a(np,np), b(np,mp)
    call rv_gaussj(a, n, np, b, m, mp)
end subroutine GAUSSJ_dynamo

subroutine GAUSSJ_dynlm(a, n, np, b, m, mp)
    implicit none
    integer :: n, np, m, mp
    real(8) :: a(np,np), b(np,mp)
    call rv_gaussj(a, n, np, b, m, mp)
end subroutine GAUSSJ_dynlm

subroutine rv_gaussj(a, n, np, b, m, mp)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    integer :: n, np, m, mp, rv_status
    integer :: i, j, k, row, column, pass, indxc(n), indxr(n), ipiv(n)
    real(8) :: a(np,np), b(np,mp), biggest, pivot_inverse, swap, factor
    common /RVERROR/ rv_status

    ! Full pivoting must swap RHS rows with the matrix rows. Only matrix
    ! columns are unscrambled at the end; the solved RHS is already ordered.
    ipiv = 0
    if (.not.all(ieee_is_finite(a(1:n,1:n)))) goto 900
    if (.not.all(ieee_is_finite(b(1:n,1:m)))) goto 900
    do pass = 1, n
        biggest = 0.d0
        row = 0
        column = 0
        do i = 1, n
            if (ipiv(i).eq.1) cycle
            do j = 1, n
                if (ipiv(j).ne.0) cycle
                if (abs(a(i,j))>biggest) then
                    biggest = abs(a(i,j))
                    row = i
                    column = j
                endif
            enddo
        enddo
        if (column.eq.0 .or. biggest<=tiny(1.d0)) goto 900
        ipiv(column) = ipiv(column)+1
        if (row.ne.column) then
            do j = 1, n
                swap = a(row,j)
                a(row,j) = a(column,j)
                a(column,j) = swap
            enddo
            do j = 1, m
                swap = b(row,j)
                b(row,j) = b(column,j)
                b(column,j) = swap
            enddo
        endif
        indxr(pass) = row
        indxc(pass) = column
        pivot_inverse = 1.d0/a(column,column)
        a(column,column) = 1.d0
        a(column,1:n) = a(column,1:n)*pivot_inverse
        b(column,1:m) = b(column,1:m)*pivot_inverse
        do i = 1, n
            if (i.eq.column) cycle
            factor = a(i,column)
            a(i,column) = 0.d0
            a(i,1:n) = a(i,1:n)-a(column,1:n)*factor
            b(i,1:m) = b(i,1:m)-b(column,1:m)*factor
        enddo
    enddo
    do pass = n, 1, -1
        if (indxr(pass).eq.indxc(pass)) cycle
        do k = 1, n
            swap = a(k,indxr(pass))
            a(k,indxr(pass)) = a(k,indxc(pass))
            a(k,indxc(pass)) = swap
        enddo
    enddo
    if (.not.all(ieee_is_finite(a(1:n,1:n)))) goto 900
    if (.not.all(ieee_is_finite(b(1:n,1:m)))) goto 900
    return
900 continue
    rv_status = 7
    a(1:n,1:n) = ieee_value(0.d0, ieee_quiet_nan)
    b(1:n,1:m) = ieee_value(0.d0, ieee_quiet_nan)
end subroutine rv_gaussj

! COVSRT expands in storage the covariance matrix covar, so as to take
! into account parameters that are being held fixed. (For the latter,
! return zero covariances.)
! From Numerical Recipes.
subroutine COVSRT (covar, npc, ma, ia, mfit)
    implicit none
    integer ::  ma, mfit, npc, ia(ma)
    real(8) :: covar(npc, npc)
    integer ::  i, j, k
    real(8) :: swap

    do i = mfit + 1, ma
        do j = 1, i
            covar(i, j) = 0.d0
            covar(j, i) = 0.d0
        enddo
    enddo

    k = mfit
    do j = ma, 1, -1
        if (ia(j).ne.0) then
            do i = 1, ma
                swap = covar(i, k)
                covar(i, k) = covar(i, j)
                covar(i, j) = swap
            enddo
            do i = 1, ma
                swap = covar(k, i)
                covar(k, i) = covar(j, i)
                covar(j, i) = swap
            enddo
            k = k - 1
        endif
    enddo
    return
end

!*****************************************************************************
!*                          ORBEL_EL2XV.F
!*****************************************************************************
!     PURPOSE: To compute cartesian positions and velocities given
!               central mass, ialpha ( = +1 for hyp., 0 for para. and
!               -1 for ellipse), and orbital elements.
!       input:
!            gm       ==> G times central mass (real scalar)
!         ialpha   ==> conic section type ( see PURPOSE, integer scalar)
!         a        ==> semi-major axis or pericentric distance if a parabola
!                          (real scalar)
!            e        ==> eccentricity (real scalar)
!            inc      ==> inclination  (real scalar)
!            capom    ==> longitude of ascending node (real scalar)
!         omega    ==> argument of perihelion (real scalar)
!         capm     ==> mean anomoly(real scalar)
!       Output:
!            x,y,z    ==>  position of object (real scalars)
!            vx,vy,vz ==>  velocity of object (real scalars)
!
!     ALGORITHM:  See Fitzpatrick "Principles of Cel. Mech."
!     REMARKS: All angles are in RADIANS
!
!     AUTHOR:  M. Duncan.
!     DATE WRITTEN:  May 11, 1992.
!     REVISIONS: May 26 - now use better Kepler solver for ellipses
!                 and hyperbolae called EHYBRID.F and FHYBRID.F
!**********************************************************************
subroutine orbel_el2xv(gm, ialpha, a, e, inc, capom, omega, capm, &
        x, y, z, vx, vy, vz)
    include 'rvmod.inc'

    !...  Inputs Only:
    integer ::  ialpha
    real(8) :: gm, a, e, inc, capom, omega, capm

    !...  Outputs:
    real(8) :: x, y, z, vx, vy, vz

    !...  Internals:
    real(8) :: cape, capf, zpara, em1
    real(8) :: sp, cp, so, co, si, ci
    real(8) :: d11, d12, d13, d21, d22, d23
    real(8) :: scap, ccap, shcap, chcap
    real(8) :: sqe, sqgma, xfac1, xfac2, ri, vfac1, vfac2
    real(8) :: orbel_ehybrid, orbel_fhybrid, orbel_zget

    vfac1 = 0
    vfac2 = 0
    xfac1 = 0
    xfac2 = 0

    !...  Executable code
    if(e<0.0) then
        !write(*,*) ' ERROR in orbel_el2xv: e<0, setting e=0!!!'
        e = 0.0
        !ialpha = -1
    endif

    !...    check for inconsistencies between ialpha and e
    em1 = e - 1.d0
    if(&
            ((ialpha.eq.0) .and. (abs(em1)>TINY))  .or.&
                    ((ialpha<0) .and. (e>1.0d0))  .or.&
                    ((ialpha>0) .and. (e<1.0d0)))  then
        e = 0.0
        ialpha = -1

        !write(*,*) 'ERROR in orbel_el2xv: ialpha and e inconsistent'
        !write(*,*) '                       ialpha = ',ialpha
        !write(*,*) '                            e = ',e
    endif

    ! Generate rotation matrices (on p. 42 of Fitzpatrick)
    call orbel_scget(omega, sp, cp)
    call orbel_scget(capom, so, co)
    call orbel_scget(inc, si, ci)
    d11 = cp * co - sp * so * ci
    d12 = cp * so + sp * co * ci
    d13 = sp * si
    d21 = -sp * co - cp * so * ci
    d22 = -sp * so + cp * co * ci
    d23 = cp * si

    ! Get the other quantities depending on orbit type ( i.e. IALPHA)
    if (ialpha .eq. -1) then
        cape = orbel_ehybrid(e, capm)
        call orbel_scget(cape, scap, ccap)
        sqe = dsqrt(1.d0 - e * e)
        sqgma = dsqrt(gm * a)
        xfac1 = a * (ccap - e)
        xfac2 = a * sqe * scap
        ri = 1.d0 / (a * (1.d0 - e * ccap))
        vfac1 = -ri * sqgma * scap
        vfac2 = ri * sqgma * sqe * ccap
    endif

    if (ialpha .eq. +1) then
        capf = orbel_fhybrid(e, capm)
        call orbel_schget(capf, shcap, chcap)
        sqe = dsqrt(e * e - 1.d0)
        sqgma = dsqrt(gm * a)
        xfac1 = a * (e - chcap)
        xfac2 = a * sqe * shcap
        ri = 1.d0 / (a * (e * chcap - 1.d0))
        vfac1 = -ri * sqgma * shcap
        vfac2 = ri * sqgma * sqe * chcap
    endif

    if (ialpha .eq. 0) then
        zpara = orbel_zget(capm)
        sqgma = dsqrt(2.d0 * gm * a)
        xfac1 = a * (1.d0 - zpara * zpara)
        xfac2 = 2.d0 * a * zpara
        ri = 1.d0 / (a * (1.d0 + zpara * zpara))
        vfac1 = -ri * sqgma * zpara
        vfac2 = ri * sqgma
    endif

    x = d11 * xfac1 + d21 * xfac2
    y = d12 * xfac1 + d22 * xfac2
    z = d13 * xfac1 + d23 * xfac2
    vx = d11 * vfac1 + d21 * vfac2
    vy = d12 * vfac1 + d22 * vfac2
    vz = d13 * vfac1 + d23 * vfac2
    return
end

!**********************************************************************
!                    ORBEL_EHYBRID.F
!**********************************************************************
!     PURPOSE:  Solves Kepler's eqn.   e is ecc.   m is mean anomaly.
!
!             Input:
!                           e ==> eccentricity anomaly. (real scalar)
!                           m ==> mean anomaly. (real scalar)
!             Returns:
!              orbel_ehybrid ==>  eccentric anomaly. (real scalar)
!
!     ALGORITHM: For e < 0.18 uses fast routine ESOLMD
!                 For larger e but less than 0.8, uses EGET
!                 For e > 0.8 uses EHIE
!     REMARKS: Only EHIE brings M and E into range (0,TWOPI)
!     AUTHOR: M. Duncan
!     DATE WRITTEN: May 25,1992.
!     REVISIONS: 2/26/93 hfl
!**********************************************************************
real(8) function orbel_ehybrid(e, m)
    include 'rvmod.inc'

    !...  Inputs Only:
    real(8) e, m

    !...  Internals:
    real(8) orbel_esolmd, orbel_eget, orbel_ehie

    !...  Executable code
    if(e < 0.18d0) then
        orbel_ehybrid = orbel_esolmd(e, m)
    else
        if(e <= 0.8d0) then
            orbel_ehybrid = orbel_eget(e, m)
        else
            orbel_ehybrid = orbel_ehie(e, m)
        endif
    endif

    return
end

!**********************************************************************
!                    ORBEL_EHIE.F
!**********************************************************************
!     PURPOSE:  Solves Kepler's eqn.   e is ecc.   m is mean anomaly.
!
!             Input:
!                           e ==> eccentricity anomaly. (real scalar)
!                           m ==> mean anomaly. (real scalar)
!             Returns:
!              orbel_ehybrid ==>  eccentric anomaly. (real scalar)
!
!     ALGORITHM: Use Danby's quartic for 3 iterations.
!                Eqn. is f(x) = x - e*sin(x+M). Note  that
!                 E = x + M. First guess is very good for e near 1.
!                 Need to first get M between 0. and PI and use
!                 symmetry to return right answer if M between PI and 2PI
!     REMARKS: Modifies M so that both E and M are in range (0,TWOPI)
!     AUTHOR: M. Duncan
!     DATE WRITTEN: May 25,1992.
!     REVISIONS:
!**********************************************************************
real(8) function orbel_ehie(e, m)
    include 'rvmod.inc'

    !...  Inputs Only:
    real(8) :: e, m

    !...  Internals:
    integer ::  iflag, nper, niter, NMAX
    real(8) :: dx, x, sa, ca, esa, eca, f, fp

    parameter (NMAX = 3)
    !...  Executable code
    ! In this section, bring M into the range (0,TWOPI) and if
    ! the result is greater than PI, solve for (TWOPI - M).
    iflag = 0
    nper = int(m / TWOPI)
    m = m - nper * TWOPI
    if (m < 0.d0) m = m + TWOPI

    if (m>PI) then
        m = TWOPI - m
        iflag = 1
    endif

    ! Make a first guess that works well for e near 1.
    x = (6.d0 * m)**(1.d0 / 3.d0) - m
    niter = 0

    ! Iteration loop
    do niter = 1, NMAX
        call orbel_scget(x + m, sa, ca)
        esa = e * sa
        eca = e * ca
        f = x - esa
        fp = 1.d0 - eca
        dx = -f / fp
        dx = -f / (fp + 0.5d0 * dx * esa)
        dx = -f / (fp + 0.5d0 * dx * (esa + 0.3333333333333333d0 * eca * dx))
        x = x + dx
    enddo

    orbel_ehie = m + x

    if (iflag.eq.1) then
        orbel_ehie = TWOPI - orbel_ehie
        m = TWOPI - m
    endif
    return
end

!------------------------------------------------------------------
!**********************************************************************
!                    ORBEL_FHYBRID.F
!**********************************************************************
!     PURPOSE:  Solves Kepler's eqn. for hyperbola using hybrid approach.
!
!             Input:
!                           e ==> eccentricity anomaly. (real scalar)
!                           n ==> hyperbola mean anomaly. (real scalar)
!             Returns:
!               orbel_fhybrid ==>  eccentric anomaly. (real scalar)
!
!     ALGORITHM: For abs(N) < 0.636*ecc -0.6 , use FLON
!               For larger N, uses FGET
!     REMARKS:
!     AUTHOR: M. Duncan
!     DATE WRITTEN: May 26,1992.
!     REVISIONS:
!     REVISIONS: 2/26/93 hfl
!**********************************************************************
real(8) function orbel_fhybrid(e, n)
    include 'rvmod.inc'

    !...  Inputs Only:
    real(8) :: e, n
    !...  Internals:
    real(8) :: abn
    real(8) :: orbel_flon, orbel_fget

    !...  Executable code
    abn = n
    if(n<0.d0) abn = -abn
    if(abn < 0.636d0 * e - 0.6d0) then
        orbel_fhybrid = orbel_flon(e, n)
    else
        orbel_fhybrid = orbel_fget(e, n)
    endif
    return
end

!**********************************************************************
!                          ORBEL_SCGET.F
!**********************************************************************
!     PURPOSE:  Given an angle, efficiently compute sin and cos.
!
!        Input:
!             angle ==> angle in radians (real scalar)
!
!        Output:
!             sx    ==>  sin(angle)  (real scalar)
!             cx    ==>  cos(angle)  (real scalar)
!
!     ALGORITHM: Obvious from the code
!     REMARKS: The HP 700 series won't return correct answers for sin
!       and cos if the angle is bigger than 3e7. We first reduce it
!       to the range [0,2pi) and use the sqrt rather than cos (it's faster)
!       BE SURE THE ANGLE IS IN RADIANS - NOT DEGREES!
!     AUTHOR:  M. Duncan.
!     DATE WRITTEN:  May 6, 1992.
!     REVISIONS:
!**********************************************************************
subroutine orbel_scget(angle, sx, cx)
    include 'rvmod.inc'

    !...  Inputs Only:
    real(8) :: angle

    !...  Output:
    real(8) :: sx, cx

    !... Internals:
    integer ::  nper
    real(8) :: x
    real(8) :: PI3BY2
    parameter(PI3BY2 = 1.5d0 * PI)

    !...  Executable code
    nper = int(angle / TWOPI)
    x = angle - nper * TWOPI
    if(x<0.d0) then
        x = x + TWOPI
    endif
    sx = sin(x)
    cx = sqrt(1.d0 - sx * sx)
    if((x > PIBY2) .and. (x <PI3BY2)) then
        cx = -cx
    endif
    return
end

!**********************************************************************
!                    ORBEL_EGET.F
!**********************************************************************
!     PURPOSE:  Solves Kepler's eqn.   e is ecc.   m is mean anomaly.
!
!             Input:
!                           e ==> eccentricity anomaly. (real scalar)
!                           m ==> mean anomaly. (real scalar)
!             Returns:
!                  orbel_eget ==>  eccentric anomaly. (real scalar)
!
!     ALGORITHM: Quartic convergence from Danby
!     REMARKS: For results very near roundoff, give it M between
!           0 and 2*pi. One can condition M before calling EGET
!           by calling my double precision function MOD2PI(M).
!           This is not done within the routine to speed it up
!           and because it works fine even for large M.
!     AUTHOR: M. Duncan
!     DATE WRITTEN: May 7, 1992.
!     REVISIONS: May 21, 1992.  Now have it go through EXACTLY two iterations
!                with the premise that it will only be called if
!                 we have an ellipse with e between 0.15 and 0.8
!**********************************************************************
real(8) function orbel_eget(e, m)
    include 'rvmod.inc'

    !...  Inputs Only:
    real(8) :: e, m

    !...  Internals:
    real(8) :: x, sm, cm, sx, cx
    real(8) :: es, ec, f, fp, fpp, fppp, dx

    !...  Executable code
    ! Function to solve Kepler's eqn for E (here called
    ! x) for given e and M. returns value of x.
    ! MAY 21 : FOR e < 0.18 use ESOLMD for speed and sufficient accuracy
    ! MAY 21 : FOR e > 0.8 use EHIE - this one may not converge fast enough.

    call orbel_scget(m, sm, cm)

    !  begin with a guess accurate to order ecc**3
    x = m + e * sm * (1.d0 + e * (cm + e * (1.d0 - 1.5d0 * sm * sm)))

    !  Go through one iteration for improved estimate
    call orbel_scget(x, sx, cx)
    es = e * sx
    ec = e * cx
    f = x - es - m
    fp = 1.d0 - ec
    fpp = es
    fppp = ec
    dx = -f / fp
    dx = -f / (fp + dx * fpp / 2.d0)
    dx = -f / (fp + dx * fpp / 2.d0 + dx * dx * fppp / 6.d0)
    orbel_eget = x + dx

    ! Do another iteration.
    ! For m between 0 and 2*pi this seems to be enough to
    ! get near roundoff error for eccentricities between 0 and 0.8
    x = orbel_eget
    call orbel_scget(x, sx, cx)
    es = e * sx
    ec = e * cx
    f = x - es - m
    fp = 1.d0 - ec
    fpp = es
    fppp = ec
    dx = -f / fp
    dx = -f / (fp + dx * fpp / 2.d0)
    dx = -f / (fp + dx * fpp / 2.d0 + dx * dx * fppp / 6.d0)

    orbel_eget = x + dx
    return
end

!**********************************************************************
!                    ORBEL_ESOLMD.F
!**********************************************************************
!     PURPOSE:  Solves Kepler's eqn.   e is ecc.   m is mean anomaly.
!
!             Input:
!                           e ==> eccentricity anomaly. (real scalar)
!                           m ==> mean anomaly. (real scalar)
!             Returns:
!                orbel_esolmd ==>  eccentric anomaly. (real scalar)
!
!     ALGORITHM: Some sort of quartic convergence from Wisdom.
!     REMARKS: ONLY GOOD FOR SMALL ECCENTRICITY SINCE IT ONLY
!         ITERATES ONCE. (GOOD FOR PLANET CALCS.)
!                ALSO DOES NOT PUT M OR E BETWEEN 0. AND 2*PI
!     INCLUDES: needs SCGET.F
!     AUTHOR: M. Duncan
!     DATE WRITTEN: May 7, 1992.
!     REVISIONS: 2/26/93 hfl
!**********************************************************************
real(8) function orbel_esolmd(e, m)
    include 'rvmod.inc'

    !...  Inputs Only:
    real(8) :: e, m

    !...  Internals:
    real(8) :: x, sm, cm, sx, cx
    real(8) :: es, ec, f, fp, fpp, fppp, dx

    !...  Executable code
    !...    Function to solve Kepler's eqn for E (here called
    !...    x) for given e and M. returns value of x.
    call orbel_scget(m, sm, cm)
    x = m + e * sm * (1.d0 + e * (cm + e * (1.d0 - 1.5d0 * sm * sm)))

    call orbel_scget(x, sx, cx)
    es = e * sx
    ec = e * cx
    f = x - es - m
    fp = 1.d0 - ec
    fpp = es
    fppp = ec
    dx = -f / fp
    dx = -f / (fp + dx * fpp / 2.d0)
    dx = -f / (fp + dx * fpp / 2.d0 + dx * dx * fppp / 6.d0)

    orbel_esolmd = x + dx
    return
end

!***************************************************************************
!                  TU4_GETACCB.F
!*************************************************************************
! GETACCB returns the bary. acc. on each of n mutually
! interacting objects by direct pairwise summation
!
!
!             Input:
!                 nbod          ==>  number of massive bodies (int scalar)
!                 mass          ==>  mass of planets (real array)
!                 j2rp2,j4rp4   ==>  J2*radii_pl^2 and  J4*radii_pl^4
!                                     (real scalars)
!                 xb,yb,zb      ==>  position of planets in beri coord
!                                    (real arrays)
!             Output:
!               axb,ayb,azb   ==>  accel in beri coord (real arrays)
!
! Remarks:  Based on Martin's NB4M routines
! Authors:  Martin Duncan
! Date:    3/8/93
! Last revision: 4/5/95
subroutine tu4_getaccb(nbod, mass, j2rp2, j4rp4, xb, yb, zb, axb, ayb, azb)
    include 'rvmod.inc'

    !...  Inputs Only:
    integer ::  nbod
    real(8) :: mass(nbod), j2rp2, j4rp4
    real(8) :: xb(nbod), yb(nbod), zb(nbod)

    !...  Output
    real(8) :: axb(nbod), ayb(nbod), azb(nbod)

    !...  Internals
    real(8) :: xx, yy, zz, rr2, fac, mi, mj
    real(8) :: axx, ayy, azz, fac1
    real(8) :: xh(NPLMAX), yh(NPLMAX), zh(NPLMAX), irh(NPLMAX)
    real(8) :: aoblx(NPLMAX), aobly(NPLMAX), aoblz(NPLMAX)
    integer ::  i, j

    !...  executable code
    xh(1) = 0.0d0
    yh(1) = 0.0d0
    zh(1) = 0.0d0

    !...  do sun part first
    axb(1) = 0.0d0
    ayb(1) = 0.0d0
    azb(1) = 0.0d0
    i = 1
    do j = i + 1, nbod
        mi = mass(i)
        mj = mass(j)
        xx = xb(i) - xb(j)
        yy = yb(i) - yb(j)
        zz = zb(i) - zb(j)
        rr2 = xx**2 + yy**2 + zz**2

        fac1 = 1.d0 / dsqrt(rr2)
        fac = fac1 / rr2

        !..      save for the J2 and J4 calculations
        xh(j) = -xx
        yh(j) = -yy
        zh(j) = -zz
        irh(j) = fac1

        axx = xx * fac
        ayy = yy * fac
        azz = zz * fac
        axb(i) = axb(i) - axx * mj
        ayb(i) = ayb(i) - ayy * mj
        azb(i) = azb(i) - azz * mj
        axb(j) = axx * mi
        ayb(j) = ayy * mi
        azb(j) = azz * mi
    enddo

    do i = 2, nbod - 1
        do j = i + 1, nbod
            mi = mass(i)
            mj = mass(j)
            xx = xb(i) - xb(j)
            yy = yb(i) - yb(j)
            zz = zb(i) - zb(j)
            rr2 = xx**2 + yy**2 + zz**2
            fac = 1.d0 / (rr2 * dsqrt(rr2))
            axx = xx * fac
            ayy = yy * fac
            azz = zz * fac
            axb(i) = axb(i) - axx * mj
            ayb(i) = ayb(i) - ayy * mj
            azb(i) = azb(i) - azz * mj
            axb(j) = axb(j) + axx * mi
            ayb(j) = ayb(j) + ayy * mi
            azb(j) = azb(j) + azz * mi
        enddo
    enddo

    if(j2rp2.ne.0.0d0) then
        call obl_acc(nbod, mass, j2rp2, j4rp4, xh, yh, zh, irh, &
                aoblx, aobly, aoblz)
        do i = 1, nbod
            axb(i) = axb(i) + aoblx(i)
            ayb(i) = ayb(i) + aobly(i)
            azb(i) = azb(i) + aoblz(i)
        enddo
    endif
    return
end

!                          COORD_H2B.F
!***********************************************************************
!     PURPOSE: Converts from Heliocentric to Barycentric coords.
!     ARGUMENTS:  Input is
!                    nbod ==> number of bodies (must be less than NBMAX)
!                             (integer)
!                   mass(*) ==>  masses (real array)
!                 xh(*),yh(*),zh(*) ==> heliocentric particle coords
!                                          (real array)
!                 vxh(*),vyh(*),vzh(*) ==> heliocentric particle velocities
!                                             (real array)
!                 Returned are
!                    xb(*),yb(*),zb(*) ==> bary. particle positions
!                                          (real array)
!                    vxb(*),vyb(*),vzb(*) ==> bary. particle velocities
!                                            (real array)
!                    msys              ==>  Total mass of of system
!                                            (real scalar)
!     Authors:  Martin Duncan
!     ALGORITHM: Obvious
!     WRITTEN:  Jan 27/93
!     REVISIONS: 2/22/94  HFL
subroutine coord_h2b(nbod, mass, xh, yh, zh, vxh, vyh, vzh, &
        xb, yb, zb, vxb, vyb, vzb, msys)
    include 'rvmod.inc'

    !...  Inputs:
    integer ::  nbod
    real(8) :: mass(NPLMAX)
    real(8) :: xh(NPLMAX), yh(NPLMAX), zh(NPLMAX)
    real(8) :: vxh(NPLMAX), vyh(NPLMAX), vzh(NPLMAX)

    !...  Outputs:
    real(8) :: xb(NPLMAX), yb(NPLMAX), zb(NPLMAX)
    real(8) :: vxb(NPLMAX), vyb(NPLMAX), vzb(NPLMAX)

    !...  Internals:
    real(8) :: msys, xtmp, ytmp, ztmp, vxtmp, vytmp, vztmp
    integer ::  n

    !...  Executable code
    msys = mass(1)
    xtmp = 0.d0
    ytmp = 0.d0
    ztmp = 0.d0
    vxtmp = 0.d0
    vytmp = 0.d0
    vztmp = 0.d0

    do n = 2, nbod
        msys = msys + mass(n)
        xtmp = xtmp + mass(n) * xh(n)
        ytmp = ytmp + mass(n) * yh(n)
        ztmp = ztmp + mass(n) * zh(n)
        vxtmp = vxtmp + mass(n) * vxh(n)
        vytmp = vytmp + mass(n) * vyh(n)
        vztmp = vztmp + mass(n) * vzh(n)
    enddo

    xb(1) = -xtmp / msys
    yb(1) = -ytmp / msys
    zb(1) = -ztmp / msys
    vxb(1) = -vxtmp / msys
    vyb(1) = -vytmp / msys
    vzb(1) = -vztmp / msys

    do n = 2, nbod
        xb(n) = xh(n) + xb(1)
        yb(n) = yh(n) + yb(1)
        zb(n) = zh(n) + zb(1)
        vxb(n) = vxh(n) + vxb(1)
        vyb(n) = vyh(n) + vyb(1)
        vzb(n) = vzh(n) + vzb(1)
    enddo
    return
end

!***********************************************************************
!                          COORD_B2H.F
!***********************************************************************
!     PURPOSE: Converts from Barycentric to Helio coords.
!     ARGUMENTS:  Input is
!                    nbod ==> number of bodies (must be less than NBMAX)
!                             (integer)
!                   mass(*) ==>  masses (real array)
!                                 NOT USED BUT INCLUDED IN ORDER TO HAVE
!                                 SYMMETRY IN SUBROUTINE CALLS
!                 xb(*),yb(*),zb(*) ==> Barycentric particle coords
!                                          (real array)
!                 vxb(*),vyb(*),vzb(*) ==> Barycentric particle velocities
!                                             (real array)
!                 Returned are
!                    xh(*),yh(*),zh(*) ==> Helio particle positions
!                                          (real array)
!                    vxh(*),vyh(*),vzh(*) ==> Helio particle velocities
!                                            (real array)
!
!     ALGORITHM: Obvious
!     REMARKS:  Can of course use this to get coords. relative to any body.
!              by changing the one subtracted off.
!
!     Authors:  Martin Duncan
!     WRITTEN:  Jan 27/93
!     REVISIONS: 2/17/95  HFL
subroutine coord_b2h(nbod, xb, yb, zb, vxb, vyb, vzb, &
        xh, yh, zh, vxh, vyh, vzh)
    include 'rvmod.inc'

    !...  Inputs:
    integer ::  nbod
    real(8) :: xb(NPLMAX), yb(NPLMAX), zb(NPLMAX)
    real(8) :: vxb(NPLMAX), vyb(NPLMAX), vzb(NPLMAX)

    !...  Outputs:
    real(8) :: xh(NPLMAX), yh(NPLMAX), zh(NPLMAX)
    real(8) :: vxh(NPLMAX), vyh(NPLMAX), vzh(NPLMAX)
    
   

    !...  Internals:
    integer ::  n

    !...  Executable code
    do n = 1, nbod
        xh(n) = xb(n) - xb(1)
        yh(n) = yb(n) - yb(1)
        zh(n) = zb(n) - zb(1)
        vxh(n) = vxb(n) - vxb(1)
        vyh(n) = vyb(n) - vyb(1)
        vzh(n) = vzb(n) - vzb(1)
    enddo
    return
end

!***************************************************************************
!                  OBL_ACC.F
!*************************************************************************
! OBL_ACC returns the BARYCENTRIC x,y,z components of the acc. on NBOD
! particles due to the oblateness of mass(1) using
! the values of J2RP2 and J4RP4 passed into the routine.
! (J2RP2 for example is the product of
! J_2 times the square of the central body's radius)
! Here we return the net acc. produced
! only by the J2 and J4 terms (i.e. including
! neither the monopole nor higher order terms).
!
!
!             Input:
!                 nbod     ==>  number of massive bodies (incl. central one)
!                 mass(*)  ==>  masses of particles (real(8) array)
!                 j2rp2    ==>  scaled value of j2 moment (real(8) scalar)
!                 j4rp4    ==>  scaled value of j4 moment (real(8) scalar)
!                                    (real(8) vectors)
!                 xh(*),yh(*),zh(*)   ==>  HELIO. positions of particles
!                 irh(*)   ==> 1./ magnitude of radius vector (real(8) vector)
!                                (passed in to save calcs.)
!             Output:
!               aoblx(*),aobly(*),aoblz(*)  ==>  BARY. components of accel
!                                        (real(8) vectors)
!
! Remarks:  aoblx(1) (for example) contains x-component of
!           bary. acc. of central body
! Authors:  Martin Duncan
! Date:    3/4/94
! Last revision:
subroutine obl_acc(nbod, mass, j2rp2, j4rp4, xh, yh, zh, irh, &
        aoblx, aobly, aoblz)
    include 'rvmod.inc'

    !...  Inputs Only:
    integer ::  nbod
    real(8) :: j2rp2, j4rp4
    real(8) :: mass(NPLMAX)
    real(8) :: xh(NPLMAX), yh(NPLMAX), zh(NPLMAX), irh(NPLMAX)

    !...  Output
    real(8) :: aoblx(NPLMAX), aobly(NPLMAX), aoblz(NPLMAX)

    !...  Internals
    integer ::  n
    real(8) :: rinv2, t0, t1, t2, t3
    real(8) :: fac1, fac2

    !...  executable code
    ! First get the bary acc. of each "planet" due to central oblate "sun"
    do n = 2, nbod
        ! Note that here we assume we know inverse of radius rather than calc. it
        ! from (x,y,z) to save the ddsqrt.
        rinv2 = irh(n)**2
        t0 = -mass(1) * rinv2 * rinv2 * irh(n)
        t1 = 1.5d0 * j2rp2
        t2 = zh(n) * zh(n) * rinv2
        t3 = 1.875d0 * j4rp4 * rinv2

        fac1 = t0 * (t1 - t3 - (5.d0 * t1 - (14.d0 - 21.d0 * t2) * t3) * t2)
        fac2 = 2.d0 * t0 * (t1 - (2.d0 - (14.d0 * t2 / 3.d0)) * t3)

        aoblx(n) = fac1 * xh(n)
        aobly(n) = fac1 * yh(n)
        aoblz(n) = (fac1 + fac2) * zh(n)
    enddo
    ! Now compute the bary. acc. of Sun due to all the planets
    aoblx(1) = 0.d0
    aobly(1) = 0.d0
    aoblz(1) = 0.d0
    do n = 2, nbod
        aoblx(1) = aoblx(1) - mass(n) * aoblx(n) / mass(1)
        aobly(1) = aobly(1) - mass(n) * aobly(n) / mass(1)
        aoblz(1) = aoblz(1) - mass(n) * aoblz(n) / mass(1)
    enddo
    return
end

!**********************************************************************
!                    ORBEL_FGET.F
!**********************************************************************
!     PURPOSE:  Solves Kepler's eqn. for hyperbola using hybrid approach.
!
!             Input:
!                           e ==> eccentricity anomaly. (real scalar)
!                        capn ==> hyperbola mean anomaly. (real scalar)
!             Returns:
!                  orbel_fget ==>  eccentric anomaly. (real scalar)
!
!     ALGORITHM: Based on pp. 70-72 of Fitzpatrick's book "Principles of
!           Cel. Mech. ".  Quartic convergence from Danby's book.
!     REMARKS:
!     AUTHOR: M. Duncan
!     DATE WRITTEN: May 11, 1992.
!     REVISIONS: 2/26/93 hfl
!**********************************************************************
real(8) function orbel_fget(e, capn)
    include 'rvmod.inc'

    !...  Inputs Only:
    real(8) :: e, capn

    !...  Internals:
    integer ::  i, IMAX
    real(8) :: tmp, x, shx, chx
    real(8) :: esh, ech, f, fp, fpp, fppp, dx
    PARAMETER (IMAX = 10)

    !...  Executable code
    ! Function to solve "Kepler's eqn" for F (here called
    ! x) for given e and CAPN.
    !  begin with a guess proposed by Danby
    if(capn < 0.d0) then
        tmp = -2.d0 * capn / e + 1.8d0
        x = -log(tmp)
    else
        tmp = +2.d0 * capn / e + 1.8d0
        x = log(tmp)
    endif

    orbel_fget = x

    do i = 1, IMAX
        call orbel_schget(x, shx, chx)
        esh = e * shx
        ech = e * chx
        f = esh - x - capn
        !        write(6,*) 'i,x,f : ',i,x,f
        fp = ech - 1.d0
        fpp = esh
        fppp = ech
        dx = -f / fp
        dx = -f / (fp + dx * fpp / 2.d0)
        dx = -f / (fp + dx * fpp / 2.d0 + dx * dx * fppp / 6.d0)
        orbel_fget = x + dx
        !   If we have converged here there's no point in going on
        if(abs(dx) <= TINY) RETURN
        x = orbel_fget
    enddo
    write(6, *) 'FGET : RETURNING WITHOUT COMPLETE CONVERGENCE'
    return
end

!**********************************************************************
!                    ORBEL_ZGET.F
!**********************************************************************
!     PURPOSE:  Solves the equivalent of Kepler's eqn. for a parabola
!          given Q (Fitz. notation.)
!
!             Input:
!                           q ==>  parabola mean anomaly. (real scalar)
!             Returns:
!                  orbel_zget ==>  eccentric anomaly. (real scalar)
!
!     ALGORITHM: p. 70-72 of Fitzpatrick's book "Princ. of Cel. Mech."
!     REMARKS: For a parabola we can solve analytically.
!     AUTHOR: M. Duncan
!     DATE WRITTEN: May 11, 1992.
!     REVISIONS: May 27 - corrected it for negative Q and use power
!            series for small Q.
!**********************************************************************
real(8) function orbel_zget(q)
    include 'rvmod.inc'

    !...  Inputs Only:
    real(8) :: q

    !...  Internals:
    integer ::  iflag
    real(8) :: x, tmp

    !...  Executable code
    iflag = 0
    if(q<0.d0) then
        iflag = 1
        q = -q
    endif

    if (q<1.d-3) then
        orbel_zget = q * (1.d0 - (q * q / 3.d0) * (1.d0 - q * q))
    else
        x = 0.5d0 * (3.d0 * q + dsqrt(9.d0 * (q**2) + 4.d0))
        tmp = x**(1.d0 / 3.d0)
        orbel_zget = tmp - 1.d0 / tmp
    endif

    if(iflag .eq.1) then
        orbel_zget = -orbel_zget
        q = -q
    endif
    return
end

!**********************************************************************
!                        ORBEL_SCHGET.F
!**********************************************************************
!     PURPOSE:  Given an angle, efficiently compute sinh and cosh.
!
!        Input:
!             angle ==> angle in radians (real scalar)
!
!        Output:
!             shx    ==>  sinh(angle)  (real scalar)
!             chx    ==>  cosh(angle)  (real scalar)
!
!     ALGORITHM: Obvious from the code
!     REMARKS: Based on the routine SCGET for sine's and cosine's.
!       We use the dsqrt rather than cosh (it's faster)
!       BE SURE THE ANGLE IS IN RADIANS AND IT CAN'T BE LARGER THAN 300
!       OR OVERFLOWS WILL OCCUR!
!     AUTHOR:  M. Duncan.
!     DATE WRITTEN:  May 6, 1992.
!     REVISIONS:
!**********************************************************************
subroutine orbel_schget(angle, shx, chx)
    include 'rvmod.inc'

    !...  Inputs Only:
    real(8) :: angle

    !...  Output:
    real(8) :: shx, chx

    !----
    !...  Executable code

    shx = sinh(angle)
    chx = dsqrt(1.d0 + shx * shx)
    return
end

!**********************************************************************
!                    ORBEL_FLON.F
!**********************************************************************
!     PURPOSE:  Solves Kepler's eqn. for hyperbola using hybrid approach.
!
!             Input:
!                           e ==> eccentricity anomaly. (real scalar)
!                        capn ==> hyperbola mean anomaly. (real scalar)
!             Returns:
!                  orbel_flon ==>  eccentric anomaly. (real scalar)
!
!     ALGORITHM: Uses power series for N in terms of F and Newton,s method
!     REMARKS: ONLY GOOD FOR LOW VALUES OF N (N < 0.636*e -0.6)
!     AUTHOR: M. Duncan
!     DATE WRITTEN: May 26, 1992.
!     REVISIONS:
!**********************************************************************
real(8) function orbel_flon(e, capn)
    include 'rvmod.inc'

    !...  Inputs Only:
    real(8) :: e, capn

    !...  Internals:
    integer ::  iflag, i, IMAX
    real(8) :: a, b, sq, biga, bigb
    real(8) :: x, x2
    real(8) :: f, fp, dx
    real(8) :: diff
    real(8) :: a0, a1, a3, a5, a7, a9, a11
    real(8) :: b1, b3, b5, b7, b9, b11
    PARAMETER (IMAX = 10)
    PARAMETER (a11 = 156.d0, a9 = 17160.d0, a7 = 1235520.d0)
    PARAMETER (a5 = 51891840.d0, a3 = 1037836800.d0)
    PARAMETER (b11 = 11.d0 * a11, b9 = 9.d0 * a9, b7 = 7.d0 * a7)
    PARAMETER (b5 = 5.d0 * a5, b3 = 3.d0 * a3)

    !...  Executable code
    ! Function to solve "Kepler's eqn" for F (here called
    ! x) for given e and CAPN. Only good for smallish CAPN
    iflag = 0
    if(capn < 0.d0) then
        iflag = 1
        capn = -capn
    endif

    a1 = 6227020800.d0 * (1.d0 - 1.d0 / e)
    a0 = -6227020800.d0 * capn / e
    b1 = a1

    !  Set iflag nonzero if capn < 0., in which case solve for -capn
    !  and change the sign of the final answer for F.
    !  Begin with a reasonable guess based on solving the cubic for small F
    a = 6.d0 * (e - 1.d0) / e
    b = -6.d0 * capn / e
    sq = dsqrt(0.25 * b * b + a * a * a / 27.d0)
    biga = (-0.5 * b + sq)**0.3333333333333333d0
    bigb = -(+0.5 * b + sq)**0.3333333333333333d0
    x = biga + bigb
    orbel_flon = x
    ! If capn is tiny (or zero) no need to go further than cubic even for
    ! e =1.
    if(capn < TINY) go to 100

    do i = 1, IMAX
        x2 = x * x
        f = a0 + x * (a1 + x2 * (a3 + x2 * (a5 + x2 * (a7 + x2 * (a9 + x2 * (a11 + x2))))))
        fp = b1 + x2 * (b3 + x2 * (b5 + x2 * (b7 + x2 * (b9 + x2 * (b11 + 13.d0 * x2)))))
        dx = -f / fp
        !        write(6,*) 'i,dx,x,f : '
        !        write(6,432) i,dx,x,f
        !432        format(1x,i3,3(2x,1p1e22.15))
        orbel_flon = x + dx
        !   If we have converged here there's no point in going on
        if(abs(dx) <= TINY) go to 100
        x = orbel_flon
    enddo

    ! Abnormal return here - we've gone thru the loop
    ! IMAX times without convergence
    if(iflag .eq. 1) then
        orbel_flon = -orbel_flon
        capn = -capn
    endif
    write(6, *) 'FLON : RETURNING WITHOUT COMPLETE CONVERGENCE'
    diff = e * sinh(orbel_flon) - orbel_flon - capn
    write(6, *) 'N, F, ecc*sinh(F) - F - N : '
    write(6, *) capn, orbel_flon, diff
    return

    !  Normal return here, but check if capn was originally negative
100 if(iflag .eq. 1) then
        orbel_flon = -orbel_flon
        capn = -capn
    endif
    return
end

!***********************************************************************
!                          COORD_J2H.F
!***********************************************************************
!     PURPOSE: Converts from Jacobi to Helio coords.
!     ARGUMENTS:  Input is
!                    nbod ==> number of bodies (must be less than NBMAX)
!                             (integer)
!                   mass(*) ==>  masses (real array)
!                 xj(*),yj(*),zj(*) ==> Jacobi particle coords
!                                          (real array)
!                 vxj(*),vyj(*),vzj(*) ==> Jacobi particle velocities
!                                             (real array)
!                 Returned are
!                    xh(*),yh(*),zh(*) ==> Helio particle positions
!                                          (real array)
!                    vxh(*),vyh(*),vzh(*) ==> Helio particle velocities
!                                            (real array)
!
!     ALGORITHM: See my notes on Nov 21.
!
!     Authors:  Martin Duncan
!     WRITTEN:  Jan 27/93
!     REVISIONS: 2/17/95  HFL
subroutine coord_j2h(nbod, mass, xj, yj, zj, vxj, vyj, vzj, &
        xh, yh, zh, vxh, vyh, vzh)
    include 'rvmod.inc'

    !...  Inputs:
    integer ::  nbod
    real(8) :: mass(NPLMAX)
    real(8) :: xj(NPLMAX), yj(NPLMAX), zj(NPLMAX)
    real(8) :: vxj(NPLMAX), vyj(NPLMAX), vzj(NPLMAX)

    !...  Outputs:
    real(8) :: xh(NPLMAX), yh(NPLMAX), zh(NPLMAX)
    real(8) :: vxh(NPLMAX), vyh(NPLMAX), vzh(NPLMAX)

    !...  Internals:
    integer ::  n
    real(8) :: sumx, sumy, sumz, sumvx, sumvy, sumvz
    real(8) :: eta(NPLMAX)

    !...  Executable code
    ! First calc. the array eta(*) then convert to jacobi coords
    eta(1) = mass(1)
    do n = 2, nbod
        eta(n) = eta(n - 1) + mass(n)
    enddo

    xh(1) = 0.d0
    yh(1) = 0.d0
    zh(1) = 0.d0
    vxh(1) = 0.d0
    vyh(1) = 0.d0
    vzh(1) = 0.d0

    xh(2) = xj(2)
    yh(2) = yj(2)
    zh(2) = zj(2)
    vxh(2) = vxj(2)
    vyh(2) = vyj(2)
    vzh(2) = vzj(2)

    sumx = mass(2) * xj(2) / eta(2)
    sumy = mass(2) * yj(2) / eta(2)
    sumz = mass(2) * zj(2) / eta(2)
    sumvx = mass(2) * vxj(2) / eta(2)
    sumvy = mass(2) * vyj(2) / eta(2)
    sumvz = mass(2) * vzj(2) / eta(2)

    do n = 3, nbod
        xh(n) = xj(n) + sumx
        yh(n) = yj(n) + sumy
        zh(n) = zj(n) + sumz
        vxh(n) = vxj(n) + sumvx
        vyh(n) = vyj(n) + sumvy
        vzh(n) = vzj(n) + sumvz

        if(n<nbod) then
            sumx = sumx + mass(n) * xj(n) / eta(n)
            sumy = sumy + mass(n) * yj(n) / eta(n)
            sumz = sumz + mass(n) * zj(n) / eta(n)
            sumvx = sumvx + mass(n) * vxj(n) / eta(n)
            sumvy = sumvy + mass(n) * vyj(n) / eta(n)
            sumvz = sumvz + mass(n) * vzj(n) / eta(n)
        endif
    enddo
    return
end

!**************************************************************************
!                              BS_INT
!**************************************************************************
! This is the subroutine that does the the bs integration step.
!
!             Input:
!              nbod          ==> number of planets  (int scalar)
!              ntp           ==> number of test particles  (int scalar)
!              mass          ==>  mass of bodies (real array)
!              j2rp2,j4rp4   ==>  J2*radii_pl^2 and  J4*radii_pl^4
!                                     (real scalars)
!              istat         ==>  status of the test paricles
!                                       (2d integer array)
!                                   istat(i,1) = 0 ==> active:  = 1 not
!                                   istat(i,2) = -1 ==> Danby did not work
!               x            ==> initial value independent variable
!                                        (real scalar)
!               h0           ==> stepsize  (real scalar)
!               y            ==> initial value dependent variables
!                                     (real array)
!               eps          ==> local truncation error tolerance
!
!             Output:
!                 y  ==> final value dependent variables  (real array)
!                 x  ==> final value independent variable (real scalar)
!                 h0 ==> recommended stepsize for the next call (real scalar)
!
! Remarks:  Based on Renu's code: mass,j2rp2,j4rp4 and istat are
!           just passed on to bs_der
! Authors:  Hal Levison
! Date:    5/17/93
! Last revision: 2/24/94
subroutine bs_int_pl(nbod, ntp, mass, j2rp2, j4rp4, x, h0, y, eps)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use rv_optimizer_state, only: opt_active, opt_covariance_active, deadline_reached
    include 'rvmod.inc'
    include 'bs.inc'

    !...  Inputs Only:
    integer ::  nbod, ntp
    real(8) :: mass(nbod), h0, eps, j2rp2, j4rp4

    !...  Input & Output
    real(8) :: x, y(N6DBS)

    !...  Internals
    real(8) :: tp(NTEMP), dy(N6DBS), d(6), alt(10), lt(10)
    integer ::  idiv, i, ii, m, l, m1, k, mmk, i1, i1max, ik, n
    real(8) :: xa, xb, varm, fl, h, hd, flt, eta2, dta, yb, c, b1
    real(8) :: den, dtn, b, var, varma
    logical lbreak

    data lt/1, 2, 3, 4, 6, 8, 12, 16, 24, 32/
    data alt/1.d0, 2.d0, 3.d0, 4.d0, 6.d0, 8.d0, 12.d0, 16.d0, 24.d0, 32.d0/

    save lt, alt
    d(:) = 0.d0
    
    varma = 0.d0

    !...  Executable code
    n = 6 * (nbod + ntp)
    xa = x
    ! An invalid trial must return to the optimizer, never retry unchanged time.
    if (.not.all(ieee_is_finite(y(1:n)))) goto 900
    if (.not.all(ieee_is_finite(mass))) goto 900
    if (.not.all(ieee_is_finite([x, h0, eps]))) goto 900
    if (eps <= 0.d0 .or. h0 == 0.d0) goto 900

    call bs_der_pl(nbod, mass, j2rp2, j4rp4, y, dy)
    if (.not.all(ieee_is_finite(dy(1:n)))) goto 900
    do i = 1, n
        ii = 12 * i
        tp(ii - 1) = dabs(y(i))
        !
        if(tp(ii - 1)<eps) then
            tp(ii - 1) = eps
        endif
        !
        tp(ii - 4) = dy(i)
        tp(ii) = y(i)
    enddo

    do idiv = 0, NTRYS
        xb = h0 + xa
        if (xb == xa .or. .not.ieee_is_finite(xb)) goto 900
        !successive extrapolations
        m = 1
        lbreak = .true.
        do while((m<=10) .and. lbreak)
            l = int(lt(m))
            fl = alt(m)
            varm = 0.d0
            m1 = min0(m - 1, 6)
            !calculation of d(k)=(h(m-k)/h(m))**2 for equation (6)
            if(m1.ne.0) then
                do k = 1, m1
                    mmk = m - k
                    flt = alt(mmk)
                    d(k) = (fl / flt)**2
                enddo
            endif
            h = h0 / fl
            hd = 0.5d0 * h
            !integration
            do i = 1, n
                ii = 12 * i
                tp(ii - 3) = tp(ii)
                y(i) = tp(ii) + hd * tp(ii - 4) !equation (3b)
            enddo
            i1max = 2 * l - 1
            x = xa

            do i1 = 1, i1max
                if (opt_active .or. opt_covariance_active) then
                    if (deadline_reached()) goto 900
                endif
                x = x + hd
                call bs_der_pl(nbod, mass, j2rp2, j4rp4, y, dy)
                if (.not.all(ieee_is_finite(dy(1:n)))) goto 800
                do i = 1, n
                    ii = 12 * i
                    tp(ii - 1) = dmax1(tp(ii - 1), dabs(y(i)))
                    eta2 = tp(ii - 3) + h * dy(i)
                    tp(ii - 3) = y(i)
                    y(i) = eta2
                enddo
            enddo

            call bs_der_pl(nbod, mass, j2rp2, j4rp4, y, dy)
            if (.not.all(ieee_is_finite(dy(1:n)))) goto 800
            do i = 1, n
                ii = 12 * i
                dta = tp(ii - 11)
                yb = (tp(ii - 3) + y(i) + hd * dy(i)) / 2.d0 !equation (3d)
                !extrapolated values
                c = yb !equation (6b)
                tp(ii - 11) = yb !equation (6a)

                if(m1.ne.0) then
                    do k = 1, m1
                        b1 = d(k) * dta
                        den = b1 - c
                        dtn = dta
                        if(den.ne.0.d0) then
                            b = (c - dta) / den
                            dtn = c * b !equation (6c)
                            c = b1 * b !equation (6d)
                        endif
                        ik = ii - 11 + k
                        dta = tp(ik)
                        tp(ik) = dtn !equation (6c)
                        yb = yb + dtn !equation (6f)
                    enddo
                    var = dabs(tp(ii - 2) - yb) / tp(ii - 1)
                    varm = dmax1(varm, var)
                endif
                tp(ii - 2) = yb
            enddo

            if(m>3) then
                if(varm<=eps) then !return results to calling program
                    x = xb
                    do i = 1, n
                        ii = 12 * i
                        y(i) = tp(ii - 2)
                    enddo
                    if (.not.all(ieee_is_finite(y(1:n)))) goto 800
                    h0 = h0 * 1.5d0 * 0.6d0**(m - 1 - m1) !recommend a new step size
                    return
                endif

                if(varm>=varma) then !calculation did not converge
                    !start again with half the step size
                    lbreak = .false.
                endif
            endif
            varma = varm
            m = m + 1
        enddo
        ! A singular intermediate approximation may resolve with a smaller
        ! step; only the initial force or an exhausted retry is a hard failure.
800     continue
        h0 = h0 / 2.d0
    enddo
900 continue
    ! Callers already reject nonfinite states. Do not print per trial or leave
    ! the last unconverged extrapolation looking like a usable model.
    x = ieee_value(0.d0, ieee_quiet_nan)
    y(1:n) = x
end

!**************************************************************************
!                              BS_DER
!**************************************************************************
! This is the subroutine that calculates the derivatives of the independant var
!
!             Input:
!              nbod  ==> number of planets  (int scalar)
!              ntp   ==> number of test particles  (int scalar)
!              mass  ==>  mass of bodies (real array)
!      j2rp2,j4rp4   ==>  J2*radii_pl^2 and  J4*radii_pl^4
!                                     (real scalars)
!             istat  ==>  status of the test paricles
!                           (2d integer array)
!                            istat(i,1) = 0 ==> active:  = 1 not
!                            istat(i,2) = -1 ==> Danby did not work
!               ybs  ==> values dependent variables  (real array)
!
!             Output:
!                dy  ==> derivatives of the independant var (real array)
!
! Remarks:  This used TU4 routines !!
! Authors:  Hal Levison
! Date:    5/17/93
! Last revision: 2/24/94
subroutine bs_der_pl(nbod, mass, j2rp2, j4rp4, ybs, dy)
    use rv_optimizer_state, only: rv_gr_dynamics
    include 'rvmod.inc'
    include 'bs.inc'

    !...  Inputs Only:
    integer ::  nbod
    real(8) :: mass(nbod), j2rp2, j4rp4
    real(8) :: ybs(6, (NTPMAX + NPLMAX))

    !...  Output
    real(8) :: dy(6, (NTPMAX + NPLMAX))

    !...  Internals
    integer :: i, j
    real(8) :: r(3), v(3), correction(3), gm, eta, radius, radial, speed2
    real(8), parameter :: c2 = 299792458.d0**2
    real(8) :: xb(NPLMAX), yb(NPLMAX), zb(NPLMAX)
    real(8) :: vxb(NPLMAX), vyb(NPLMAX), vzb(NPLMAX)
    real(8) :: axb(NPLMAX), ayb(NPLMAX), azb(NPLMAX)

    !...  Executable code
    !...  move things so that I can deal with it
    do i = 1, nbod
        xb(i) = ybs(1, i)
        yb(i) = ybs(2, i)
        zb(i) = ybs(3, i)
        vxb(i) = ybs(4, i)
        vyb(i) = ybs(5, i)
        vzb(i) = ybs(6, i)
    enddo

    call tu4_getaccb(nbod, mass, j2rp2, j4rp4, xb, yb, zb, axb, ayb, azb)
    if (rv_gr_dynamics) then
        ! Pairwise star-planet 1PN correction, in SI units. This retains
        ! stellar reflex and leaves the other native Newtonian APIs unchanged.
        do j = 2, nbod
            r = ybs(1:3,j)-ybs(1:3,1)
            v = ybs(4:6,j)-ybs(4:6,1)
            gm = mass(1)+mass(j)
            radius = sqrt(dot_product(r,r))
            radial = dot_product(r,v)
            speed2 = dot_product(v,v)
            eta = mass(1)*mass(j)/gm**2
            correction = gm/(c2*radius**3)* &
                (((4.d0+2.d0*eta)*gm/radius-(1.d0+3.d0*eta)*speed2 &
                +1.5d0*eta*(radial/radius)**2)*r+(4.d0-2.d0*eta)*radial*v)
            axb(j) = axb(j)+mass(1)/gm*correction(1)
            ayb(j) = ayb(j)+mass(1)/gm*correction(2)
            azb(j) = azb(j)+mass(1)/gm*correction(3)
            axb(1) = axb(1)-mass(j)/gm*correction(1)
            ayb(1) = ayb(1)-mass(j)/gm*correction(2)
            azb(1) = azb(1)-mass(j)/gm*correction(3)
        enddo
    endif
    !.... moves things intp dy array
    do i = 1, nbod
        dy(1, i) = ybs(4, i)
        dy(2, i) = ybs(5, i)
        dy(3, i) = ybs(6, i)
        dy(4, i) = axb(i)
        dy(5, i) = ayb(i)
        dy(6, i) = azb(i)
    enddo
    return
end

! Exact elliptic RV in h=e*sin(omega), k=e*cos(omega), lambda=M+omega.
! p = (K, P_days, h, k, lambda_radians, omega_dot_radians_per_year).
! x is elapsed days. Derivatives are with respect to these six parameters.
subroutine rv_hkl_exact(x, p, y, dy)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    implicit none
    real(8), intent(in) :: x, p(6)
    real(8), intent(out) :: y, dy(6)
    real(8) :: twopi, delta, cd, sd, h, k, e2, ecc, s, ell
    real(8) :: f, lo, hi, residual, candidate, cf, sf, q, r, den, b, unit_rv
    real(8) :: df(3), ds(3), dq(3), db(3), dv(3)
    integer :: iteration

    y = ieee_value(0.d0, ieee_quiet_nan)
    dy = y
    if (.not.all(ieee_is_finite(p)) .or. .not.ieee_is_finite(x)) return
    e2 = p(3)**2 + p(4)**2
    if (p(2) <= 0.d0 .or. e2 >= 1.d0) return

    twopi = 2.d0 * acos(-1.d0)
    delta = p(6) * x / 365.25d0
    cd = cos(delta)
    sd = sin(delta)
    h = p(3) * cd + p(4) * sd
    k = p(4) * cd - p(3) * sd
    ecc = sqrt(e2)
    s = sqrt(1.d0 - e2)
    ell = modulo(p(5) + twopi*x/p(2) + delta, twopi)

    ! Eccentric longitude F obeys F - k*sin(F) + h*cos(F) = ell.
    ! Its derivative is positive for every elliptic orbit. Safeguard Newton
    ! with the guaranteed bracket [ell-e, ell+e], including the e=0 limit.
    lo = ell - ecc
    hi = ell + ecc
    f = ell
    do iteration = 1, 100
        cf = cos(f)
        sf = sin(f)
        residual = f - k*sf + h*cf - ell
        if (abs(residual) <= 4.d0*epsilon(f)*max(1.d0, abs(ell))) exit
        if (residual > 0.d0) then
            hi = f
        else
            lo = f
        endif
        den = 1.d0 - k*cf - h*sf
        candidate = f - residual/den
        if (candidate <= lo .or. candidate >= hi) candidate = 0.5d0*(lo+hi)
        f = candidate
    enddo
    if (iteration > 100) return

    q = k*cf + h*sf
    r = -k*sf + h*cf
    den = 1.d0 - q
    b = cf - k*q/(1.d0+s)
    unit_rv = s*b/den
    y = p(1)*unit_rv

    ! Local derivatives with respect to the rotated h, k and longitude.
    df = (/ -cf/den, sf/den, 1.d0/den /)
    ds = (/ -h/s, -k/s, 0.d0 /)
    dq = (/ sf, cf, 0.d0 /) + r*df
    db = -sf*df - k*dq/(1.d0+s) + k*q*ds/(1.d0+s)**2
    db(2) = db(2) - q/(1.d0+s)
    dv = p(1)*((ds*b+s*db)/den + s*b*dq/den**2)

    ! Rotate gradients back to the orbital elements at the reference epoch.
    dy(1) = unit_rv
    dy(2) = dv(3)*(-twopi*x/p(2)**2)
    dy(3) = dv(1)*cd - dv(2)*sd
    dy(4) = dv(1)*sd + dv(2)*cd
    dy(5) = dv(3)
    dy(6) = (dv(1)*k - dv(2)*h + dv(3))*x/365.25d0
end subroutine rv_hkl_exact

! Simplex covariance: observed likelihood curvature for Keplerian fits,
! numerical Gauss-Newton/Fisher information for integration-based fits.
! Differentiate in scaled coordinates; no reduced-chi-square multiplier is
! needed because measurement variance (including jitter) is in the likelihood.
subroutine simplex_covariance(mode, ndata, x, y, sig, ts, a, ia, ma, mfit, &
        hkl, jit_flag, epsil, deltat, npl, planets, coplar_inc, covar)
    use, intrinsic :: ieee_arithmetic
    use rv_optimizer_state, only: deadline_reached, budget_reached, rv_constraints_active, &
        rv_lower, rv_upper, rv_prior_terms, rv_valid_orbits
    implicit none
    integer :: mode, ndata, ma, mfit, hkl, jit_flag, npl, coplar_inc
    integer :: ts(ndata), ia(200), planets(npl), slots(mfit)
    integer :: i, j, k, attempt, count
    real(8) :: x(ndata), y(ndata), sig(ndata), a(200), covar(200,200)
    real(8) :: epsil, deltat, q(mfit), base(mfit), step(mfit)
    real(8) :: hess(mfit,mfit), lower(mfit,mfit), invlower(mfit,mfit)
    real(8) :: f0, fp, fm, fpp, fpm, fmp, fmm, curvature, value, nan
    covar = 0.d0
    if (mfit.eq.0) return
    nan = ieee_value(0.d0, ieee_quiet_nan)
    count = 0
    do i = 1, ma
        if (ia(i).ne.0) then
            count = count + 1
            slots(count) = i
            base(count) = a(i)
        endif
    enddo
    ! Mark free errors unavailable unless the entire inverse succeeds.
    do i = 1, mfit
        covar(slots(i),slots(i)) = nan
    enddo
    if (deadline_reached() .or. budget_reached()) return
    if (rv_constraints_active) then
        do i = 1, mfit
            if (min(a(slots(i))-rv_lower(slots(i)),rv_upper(slots(i))-a(slots(i))) &
                    <=1.d-8*max(1.d0,abs(a(slots(i))))) return
        enddo
    endif
    if (mode.eq.1) then
        call dynamical_information()
    else
    q = base
    call evaluate(q, f0)
    if (.not.ieee_is_finite(f0)) return
    do i = 1, mfit
        if (deadline_reached() .or. budget_reached()) return
        step(i) = epsilon(1.d0)**0.25d0 * max(abs(base(i)), 1.d0)
        ! Grow small steps to resolve curvature above likelihood roundoff.
        do attempt = 1, 8
            if (rv_constraints_active) then
                step(i) = min(step(i),0.25d0*(a(slots(i))-rv_lower(slots(i))), &
                    0.25d0*(rv_upper(slots(i))-a(slots(i))))
            endif
            q = base
            q(i) = base(i) + step(i)
            call evaluate(q, fp)
            q(i) = base(i) - step(i)
            call evaluate(q, fm)
            curvature = fp + fm - 2.d0*f0
            if (.not.ieee_is_finite(curvature)) return
            if (abs(curvature).gt.1.d-5) exit
            if (attempt.lt.8) step(i) = step(i)*2.d0
        enddo
        hess(i,i) = curvature
    enddo
    do i = 1, mfit
        do j = 1, i-1
            if (deadline_reached() .or. budget_reached()) return
            q = base
            q(i) = base(i)+step(i)
            q(j) = base(j)+step(j)
            call evaluate(q, fpp)
            q(j) = base(j)-step(j)
            call evaluate(q, fpm)
            q(i) = base(i)-step(i)
            call evaluate(q, fmm)
            q(j) = base(j)+step(j)
            call evaluate(q, fmp)
            hess(i,j) = (fpp-fpm-fmp+fmm)/4.d0
            hess(j,i) = hess(i,j)
        enddo
    enddo
    endif
    ! Cholesky rejects non-positive curvature rather than fabricating errors.
    lower = 0.d0
    do i = 1, mfit
        do j = 1, i
            value = hess(i,j) - dot_product(lower(i,1:j-1),lower(j,1:j-1))
            if (.not.ieee_is_finite(value)) return
            if (i.eq.j) then
                if (value.le.max(1.d-12*abs(hess(i,i)),tiny(1.d0))) return
                lower(i,j) = sqrt(value)
            else
                lower(i,j) = value/lower(j,j)
            endif
        enddo
    enddo
    invlower = 0.d0
    do j = 1, mfit
        do i = j, mfit
            value = 0.d0
            if (i.eq.j) value = 1.d0
            do k = j, i-1
                value = value-lower(i,k)*invlower(k,j)
            enddo
            invlower(i,j) = value/lower(i,i)
        enddo
    enddo
    do i = 1, mfit
        do j = 1, mfit
            covar(slots(i),slots(j)) = &
                dot_product(invlower(:,i),invlower(:,j))*step(i)*step(j)
        enddo
    enddo
contains
    ! For integration-based RVs use the LM/Gauss-Newton information matrix.
    ! First differences of the model avoid cancellation in second differences
    ! of the total likelihood. Add Gaussian variance information for free jitter.
    subroutine dynamical_information()
        real(8) :: plus(ndata), minus(ndata), fine(ndata), coarse(ndata)
        real(8) :: jac(ndata,mfit), varjac(ndata,mfit), variance(ndata)
        real(8) :: parameters(200), contributions(npl,ndata), delta, noise, max_delta
        real(8) :: penalty, gradient(200), curvature(200)
        logical :: valid
        integer :: column, row, index, dataset, ndatasets, trial, jitter_index
        ndatasets = (ma-7*npl-2)/2
        jac = 0.d0
        varjac = 0.d0
        do row = 1, ndata
            dataset = ts(row)
            if (jit_flag.ne.0) dataset = 1
            jitter_index = 7*npl+ndatasets+dataset
            variance(row) = sig(row)**2 + a(jitter_index)**2
        enddo
        do column = 1, mfit
            if (deadline_reached() .or. budget_reached()) then
                hess = nan
                return
            endif
            index = slots(column)
            step(column) = epsilon(1.d0)**(1.d0/3.d0)*max(abs(base(column)),1.d0)
            if (index.gt.7*npl .and. index.le.7*npl+ndatasets) then
                where (ts.eq.index-7*npl) jac(:,column) = step(column)
            elseif (index.gt.7*npl+ndatasets .and. index.le.7*npl+2*ndatasets) then
                do row = 1, ndata
                    dataset = ts(row)
                    if (jit_flag.ne.0) dataset = 1
                    if (index.eq.7*npl+ndatasets+dataset) &
                        varjac(row,column) = 2.d0*a(index)*step(column)
                enddo
            elseif (index.eq.ma-1) then
                jac(:,column) = (x/86400.d0)*step(column)
            elseif (index.eq.ma) then
                jac(:,column) = (x/86400.d0)**2*step(column)
            else
                delta = step(column)
                max_delta = huge(1.d0)
                if (rv_constraints_active) then
                    max_delta = 0.25d0*min(a(index)-rv_lower(index),rv_upper(index)-a(index))
                    delta = min(delta,max_delta)
                endif
                ! Check derivatives at two scales; enlarge steps when integration
                ! noise dominates. No changes are made to the fitted parameters.
                do trial = 1, 6
                    parameters = a
                    parameters(index) = a(index)+delta
                    if (.not.rv_valid_orbits(parameters,ma)) then
                        hess = nan
                        return
                    endif
                    call RVKEP_dynamo(x, parameters, plus, contributions, ma, &
                            ndata, epsil, deltat, hkl, planets, ts, coplar_inc)
                    parameters = a
                    parameters(index) = a(index)-delta
                    if (.not.rv_valid_orbits(parameters,ma)) then
                        hess = nan
                        return
                    endif
                    call RVKEP_dynamo(x, parameters, minus, contributions, ma, &
                            ndata, epsil, deltat, hkl, planets, ts, coplar_inc)
                    fine = (plus-minus)/(2.d0*delta)
                    parameters = a
                    parameters(index) = a(index)+2.d0*delta
                    if (.not.rv_valid_orbits(parameters,ma)) then
                        hess = nan
                        return
                    endif
                    call RVKEP_dynamo(x, parameters, plus, contributions, ma, &
                            ndata, epsil, deltat, hkl, planets, ts, coplar_inc)
                    parameters = a
                    parameters(index) = a(index)-2.d0*delta
                    if (.not.rv_valid_orbits(parameters,ma)) then
                        hess = nan
                        return
                    endif
                    call RVKEP_dynamo(x, parameters, minus, contributions, ma, &
                            ndata, epsil, deltat, hkl, planets, ts, coplar_inc)
                    coarse = (plus-minus)/(4.d0*delta)
                    noise = sqrt(sum((fine-coarse)**2/variance))
                    if (noise.le.0.01d0*max(sqrt(sum(coarse**2/variance)),1.d-10)) exit
                    if (trial.lt.6) delta = min(2.d0*delta,max_delta)
                enddo
                ! An unresolved derivative must not produce a spurious error.
                if (.not.all(ieee_is_finite(coarse)) .or. &
                        noise.gt.0.01d0*max(sqrt(sum(coarse**2/variance)),1.d-10)) then
                    hess = nan
                    return
                endif
                step(column) = 2.d0*delta
                jac(:,column) = coarse*step(column)
            endif
        enddo
        do column = 1, mfit
            do row = 1, mfit
                hess(row,column) = sum(jac(:,row)*jac(:,column)/variance) + &
                        0.5d0*sum(varjac(:,row)*varjac(:,column)/variance**2)
            enddo
        enddo
        call rv_prior_terms(a, ma, penalty, gradient, curvature, valid)
        if (.not.valid) then
            hess = nan
            return
        endif
        do column = 1, mfit
            hess(column,column) = hess(column,column)+curvature(slots(column))*step(column)**2
        enddo
    end subroutine dynamical_information

    subroutine evaluate(parameters, result)
        real(8) :: parameters(mfit), result, scratch(200)
        if (deadline_reached() .or. budget_reached()) then
            result = nan
            return
        endif
        if (mode.eq.0) then
            call compute_abs_loglik_kep(ndata, x, y, parameters, scratch, &
                    ma, mfit, ts, sig, result, a, ia, hkl, jit_flag)
        else
            call compute_abs_loglik_dyn(ndata, x, y, parameters, ma, mfit, &
                    ts, sig, result, a, ia, epsil, deltat, hkl, planets, &
                    coplar_inc, jit_flag)
        endif
    end subroutine evaluate
end subroutine simplex_covariance

! Opt-in Keplerian RV + primary-transit model. Existing fitting APIs are unchanged.
! planets: K[m/s], P[day], e, omega[deg], M(epoch)[deg], i[deg], node[deg], a/Rstar, Rp/Rstar.
! Dataset IDs are 1..60. set_parameters: offset, jitter, four LD coefficients.
! No observations, likelihood, random noise, or optimization are evaluated here.
subroutine rv_transit_model(times, dataset, planets, stellar_radius, epoch, &
        ld_laws, set_parameters, exposure, samples, nquad, &
        rv, flux, model_flux, jitter, planet_radius, status, nobs, npl)
    implicit none
    integer, intent(in) :: nobs, npl, nquad, dataset(nobs), ld_laws(60), samples(60)
    real(8), intent(in) :: times(nobs), planets(npl, 9), stellar_radius, epoch
    real(8), intent(in) :: set_parameters(60, 6), exposure(60)
    real(8), intent(out) :: rv(nobs), flux(nobs), model_flux(nobs), jitter(nobs), planet_radius(npl)
    integer, intent(out) :: status
    real(8) :: rv_parts(nobs, npl)
    call rv_transit_model_parts(times, dataset, planets, stellar_radius, epoch, &
        ld_laws, set_parameters, exposure, samples, nquad, &
        rv, flux, model_flux, jitter, planet_radius, &
        rv_parts, status, nobs, npl)
end subroutine rv_transit_model

subroutine rv_transit_model_parts(times, dataset, planets, stellar_radius, epoch, &
        ld_laws, set_parameters, exposure, samples, nquad, &
        rv, flux, model_flux, jitter, planet_radius, rv_parts, status, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: nobs, npl, nquad, dataset(nobs), ld_laws(60), samples(60)
    real(8), intent(in) :: times(nobs), planets(npl, 9), stellar_radius, epoch
    real(8), intent(in) :: set_parameters(60, 6), exposure(60)
    real(8), intent(out) :: rv(nobs), flux(nobs), model_flux(nobs), jitter(nobs), planet_radius(npl)
    real(8), intent(out) :: rv_parts(nobs, npl)
    integer, intent(out) :: status
    real(8), parameter :: pi = 3.1415926535897932384626433832795d0
    real(8) :: gx(nquad), gw(nquad), ld_coeff(4), norm, norms(60), time, anomaly, ecc, omega, inc, node
    real(8) :: ea, lo, hi, residual, trial, den, sq, x, y, xx, yy, zz, cf, sf, rv_sum, flux_sum
    real(8) :: distances(9), sizes(9), angles(9)
    real(8) :: cw(npl), sw(npl), ci(npl), si(npl), sqecc(npl), phase0(npl), lambda0(npl), motion(npl), nodes(npl)
    real(8) :: theta, ct, st, ce, se
    integer :: i, j, k, s, d, n, law
    status = 1
    rv_parts = 0.d0
    rv = 0.d0
    flux = 1.d0
    model_flux = 1.d0
    jitter = 0.d0
    planet_radius = 0.d0
    if (nobs < 0 .or. npl < 0 .or. npl > 9 .or. nquad < 16 .or. nquad > 1024) then
        return
    endif
    if (.not.all(ieee_is_finite(times)) .or. .not.all(ieee_is_finite(planets))) then
        return
    endif
    if (.not.all(ieee_is_finite(set_parameters)) .or. .not.all(ieee_is_finite(exposure))) then
        return
    endif
    if (.not.ieee_is_finite(stellar_radius) .or. .not.ieee_is_finite(epoch)) then
        return
    endif
    if (stellar_radius <= 0.d0 .or. any(dataset < 1) .or. any(dataset > 60)) then
        return
    endif
    if (any(ld_laws < 0) .or. any(ld_laws > 6) .or. any(samples < 1) .or. any(samples > 1001)) then
        return
    endif
    if (any(exposure < 0.d0) .or. any(set_parameters(:, 2) < 0.d0)) then
        return
    endif
    if (any(planets(:, 1) < 0.d0) .or. any(planets(:, 2) <= 0.d0)) then
        return
    endif
    if (any(planets(:, 3) < 0.d0) .or. any(planets(:, 3) >= 1.d0)) then
        return
    endif
    if (any(planets(:, 6) < 0.d0) .or. any(planets(:, 6) > 180.d0)) then
        return
    endif
    if (any(planets(:, 8) <= 0.d0) .or. any(planets(:, 9) < 0.d0)) then
        return
    endif
    call rv_transit_quadrature(nquad, gx, gw)
    ! Validate profiles before filling any observation model, including unused slots.
    do d = 1, 60
        ld_coeff = set_parameters(d, 3:6)
        call rv_transit_profile(ld_laws(d), ld_coeff, norms(d), status)
        if (status /= 0) then
            return
        endif
    enddo
    planet_radius = planets(:, 9) * stellar_radius
    do j = 1, npl
        omega = planets(j, 4) * pi / 180.d0
        inc = planets(j, 6) * pi / 180.d0
        cw(j) = cos(omega)
        sw(j) = sin(omega)
        ci(j) = cos(inc)
        si(j) = sin(inc)
        sqecc(j) = sqrt(1.d0 - planets(j, 3) ** 2)
        phase0(j) = modulo(planets(j, 5) * pi / 180.d0, 2.d0 * pi)
        lambda0(j) = phase0(j) + omega
        motion(j) = 2.d0 * pi / planets(j, 2)
        nodes(j) = planets(j, 7) * pi / 180.d0
    enddo
    do i = 1, nobs
        d = dataset(i)
        law = ld_laws(d)
        ld_coeff = set_parameters(d, 3:6)
        norm = norms(d)
        rv_sum = 0.d0
        flux_sum = 0.d0
        do s = 1, samples(d)
            time = times(i) - epoch
            if (samples(d) > 1) then
                time = time + exposure(d) * ((s - 1.d0) / (samples(d) - 1.d0) - 0.5d0)
            endif
            n = 0
            do j = 1, npl
                ecc = planets(j, 3)
                if (ecc == 0.d0) then
                    ! Circular orbits need no eccentric anomaly solve or
                    ! per-sample rotation of the orbital-plane coordinates.
                    theta = lambda0(j) + motion(j) * modulo(time, planets(j, 2))
                    ct = cos(theta)
                    st = sin(theta)
                    trial = planets(j, 1) * ct
                    xx = planets(j, 8) * ct
                    yy = planets(j, 8) * st * ci(j)
                    zz = planets(j, 8) * st * si(j)
                else
                    anomaly = modulo(phase0(j) + motion(j) * modulo(time, planets(j, 2)) + pi, 2.d0 * pi) - pi
                    lo = -pi
                    hi = pi
                    ea = anomaly
                    do k = 1, 100
                        se = sin(ea)
                        ce = cos(ea)
                        residual = ea - ecc * se - anomaly
                        if (abs(residual) < 2.d-15) then
                            exit
                        endif
                        if (residual < 0.d0) then
                            lo = ea
                        else
                            hi = ea
                        endif
                        trial = ea - residual / (1.d0 - ecc * ce)
                        if (trial <= lo .or. trial >= hi) then
                            trial = 0.5d0 * (lo + hi)
                        endif
                        ea = trial
                    enddo
                    if (k > 100) then
                        status = 2
                        return
                    endif
                    den = 1.d0 - ecc * ce
                    cf = (ce - ecc) / den
                    sf = sqecc(j) * se / den
                    trial = planets(j, 1) * (cw(j) * (cf + ecc) - sw(j) * sf)
                    x = planets(j, 8) * (ce - ecc)
                    y = planets(j, 8) * sqecc(j) * se
                    xx = x * cw(j) - y * sw(j)
                    yy = (x * sw(j) + y * cw(j)) * ci(j)
                    zz = (x * sw(j) + y * cw(j)) * si(j)
                endif
                rv_sum = rv_sum + trial
                rv_parts(i, j) = rv_parts(i, j) + trial / samples(d)
                if (zz <= 0.d0 .or. planets(j, 9) == 0.d0) then
                    cycle
                endif
                if (sqrt(xx * xx + yy * yy) >= 1.d0 + planets(j, 9)) then
                    cycle
                endif
                n = n + 1
                distances(n) = sqrt(xx * xx + yy * yy)
                sizes(n) = planets(j, 9)
                angles(n) = atan2(yy, xx) + nodes(j)
            enddo
            call rv_transit_disk(n, distances(1:n), sizes(1:n), angles(1:n), &
                law, ld_coeff, nquad, gx, gw, norm, trial)
            flux_sum = flux_sum + trial
        enddo
        rv(i) = rv_sum / samples(d)
        flux(i) = flux_sum / samples(d)
        ! GUI convention compares observed_flux + offset with physical flux.
        model_flux(i) = flux(i) - set_parameters(d, 1)
        jitter(i) = set_parameters(d, 2)
    enddo
    status = 0
end subroutine rv_transit_model_parts

! Shared limb-darkening validation and normalization for both orbit models.
subroutine rv_transit_profile(law, ld_coeff, norm, status)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: law
    real(8), intent(in) :: ld_coeff(4)
    real(8), intent(out) :: norm
    integer, intent(out) :: status
    integer :: iteration, k
    real(8) :: mu, v, rv_transit_intensity
    external :: rv_transit_intensity
    status = 1
    norm = 0.d0
    if (law < 0 .or. law > 6 .or. .not.all(ieee_is_finite(ld_coeff))) then
        return
    endif
    if (law == 6 .and. ld_coeff(2) <= 0.d0) then
        return
    endif
        select case(law)
        case(0)
        norm = 1.d0
        case(1)
        norm = 1.d0 - ld_coeff(1) / 3.d0
        case(2)
        norm = 1.d0 - ld_coeff(1) / 3.d0 - ld_coeff(2) / 6.d0
        case(3)
        norm = 1.d0
            do iteration = 1, 4
                norm = norm - ld_coeff(iteration) * iteration / (iteration + 4.d0)
            enddo
        case(4)
        norm = 1.d0 - ld_coeff(1) / 3.d0 - ld_coeff(2) / 5.d0
        case(5)
        norm = 1.d0 - ld_coeff(1) / 3.d0 + 2.d0 * ld_coeff(2) / 9.d0
        case(6)
        norm = 1.d0 - ld_coeff(1) * ld_coeff(2) / (ld_coeff(2) + 2.d0)
        end select
    if (.not.ieee_is_finite(norm) .or. norm <= 0.d0) then
        return
    endif
    if (law <= 2) then
        v = 1.d0 - ld_coeff(1)
        if (law == 0) then
            v = 1.d0
        endif
        if (law == 2) then
            v = v - ld_coeff(2)
        endif
        if (v < - 1.d-12) then
            return
        endif
        if (law == 2 .and. ld_coeff(2) < 0.d0) then
            mu = -ld_coeff(1) / (2.d0 * ld_coeff(2))
            if (mu > 0.d0 .and. mu < 1.d0) then
                v = 1.d0 - ld_coeff(1) * mu - ld_coeff(2) * mu * mu
                if (v < - 1.d-12) then
                    return
                endif
            endif
        endif
        status = 0
        return
    endif
    do k = 0, 1000
        mu = k / 1000.d0
        v = rv_transit_intensity(law, ld_coeff, mu)
        if (.not.ieee_is_finite(v) .or. v < - 1.d-12) then
            return
        endif
    enddo
    status = 0
end subroutine rv_transit_profile

real(8) function rv_transit_intensity(law, ld_coeff, mu) result(v)
        implicit none
        integer, intent(in) :: law
        real(8), intent(in) :: ld_coeff(4)
        real(8), intent(in) :: mu
        integer :: k
        select case(law)
        case(0)
        v = 1.d0
        case(1)
        v = 1.d0 - ld_coeff(1) * (1.d0 - mu)
        case(2)
        v = 1.d0 - ld_coeff(1) * (1.d0 - mu) - ld_coeff(2) * (1.d0 - mu) ** 2
        case(3)
        v = 1.d0
            do k = 1, 4
                v = v - ld_coeff(k) * (1.d0 - mu ** (0.5d0 * k))
            enddo
        case(4)
        v = 1.d0 - ld_coeff(1) * (1.d0 - mu) - ld_coeff(2) * (1.d0 - sqrt(mu))
        case(5)
        v = 1.d0 - ld_coeff(1) * (1.d0 - mu)
            if (mu > 0.d0) then
                v = v - ld_coeff(2) * mu * log(mu)
            endif
        case(6)
        v = 1.d0 - ld_coeff(1) * (1.d0 - mu ** ld_coeff(2))
        end select
end function rv_transit_intensity


subroutine rv_transit_quadrature(nquad, gx, gw)
        implicit none
        integer, intent(in) :: nquad
        real(8), intent(out) :: gx(nquad), gw(nquad)
        real(8), parameter :: pi = 3.1415926535897932384626433832795d0
        integer, save :: cached_order = 0
        real(8), save :: cached_x(1024), cached_w(1024)
        integer :: iteration
        integer :: k, l
        real(8) :: a, b, p1, p2, p3, derivative
        if (nquad == cached_order) then
            gx = cached_x(1:nquad)
            gw = cached_w(1:nquad)
            return
        endif
        do k = 1, (nquad + 1) / 2
            a = cos(pi * (k - 0.25d0) / (nquad + 0.5d0))
            do l = 1, 100
                p1 = 1.d0
                p2 = 0.d0
                do iteration = 1, nquad
                    p3 = p2
                    p2 = p1
                    p1 = ((2.d0 * iteration - 1.d0) * a * p2 - (iteration - 1.d0) * p3) / iteration
                enddo
                derivative = nquad * (a * p1 - p2) / (a * a - 1.d0)
                b = a
                a = b - p1 / derivative
                if (abs(a - b) < 2.d-15) then
                    exit
                endif
            enddo
            gx(k) = -a
            gx(nquad + 1 - k) = a
            gw(k) = 2.d0 / ((1.d0 - a * a) * derivative ** 2)
            gw(nquad + 1 - k) = gw(k)
        enddo
        cached_x(1:nquad) = gx
        cached_w(1:nquad) = gw
        cached_order = nquad
end subroutine rv_transit_quadrature


! The same annular occultation integral is used by Keplerian and N-body models.
subroutine rv_transit_disk(n, d, p, phi, law, ld_coeff, nquad, gx, gw, norm, value)
    implicit none
    integer, intent(in) :: n, law, nquad
    real(8), intent(in) :: d(n), p(n), phi(n), ld_coeff(4), gx(nquad), gw(nquad), norm
    real(8), intent(out) :: value
    real(8), parameter :: pi = 3.1415926535897932384626433832795d0
    real(8) :: rv_transit_intensity, linear, quadratic
    logical :: analytic_ok
    external :: rv_transit_intensity
    if (n == 1 .and. (law == 1 .or. law == 2)) then
        linear = ld_coeff(1)
        quadratic = 0.d0
        if (law == 2) then
            quadratic = ld_coeff(2)
        endif
        call rv_transit_quadratic(d(1), p(1), linear, quadratic, value, analytic_ok)
        if (analytic_ok) then
            return
        endif
    endif
    value = disk_flux(n, d, p, phi)
contains
    real(8) function disk_flux(n, d, p, phi) result(value)
        integer, intent(in) :: n
        real(8), intent(in) :: d(n), p(n), phi(n)
        real(8) :: edges(20), lo, hi, r, theta, jac, blocked, total, tmp, mu, area, ca, cb
        integer :: k, l, m, ne
        value = 1.d0
        if (n == 0) then
            return
        endif
        if (n == 1 .and. law == 0) then
            if (d(1) >= 1.d0 + p(1) .or. p(1) == 0.d0) then
                return
            endif
            if (d(1) <= abs(1.d0 - p(1))) then
                value = 1.d0 - min(1.d0, p(1) ** 2)
                return
            endif
            ca = max( -1.d0, min(1.d0, (d(1) ** 2 + 1.d0 - p(1) ** 2) / (2.d0 * d(1))))
            cb = max( -1.d0, min(1.d0, (d(1) ** 2 + p(1) ** 2 - 1.d0) / (2.d0 * d(1) * p(1))))
            area = acos(ca) + p(1) ** 2 * acos(cb) - 0.5d0 * sqrt(max(0.d0, &
                ( -d(1) + 1.d0 + p(1)) * (d(1) + 1.d0 - p(1)) * (d(1) - 1.d0 + p(1)) * (d(1) + 1.d0 + p(1))))
            value = max(0.d0, min(1.d0, 1.d0 - area / pi))
            return
        endif
        edges = 0.d0
        edges(2) = 1.d0
        ne = 2
        do k = 1, n
            ne = ne + 1
            edges(ne) = max(0.d0, min(1.d0, abs(d(k) - p(k))))
            ne = ne + 1
            edges(ne) = max(0.d0, min(1.d0, d(k) + p(k)))
        enddo
        do k = 2, ne
            tmp = edges(k)
            l = k - 1
            do while (l >= 1)
                if (edges(l) <= tmp) then
                    exit
                endif
                edges(l + 1) = edges(l)
                l = l - 1
            enddo
            edges(l + 1) = tmp
        enddo
        total = 0.d0
        do k = 1, ne - 1
            lo = edges(k)
            hi = edges(k + 1)
            if (hi <= lo) then
                cycle
            endif
            do m = 1, nquad
                theta = (gx(m) + 1.d0) * pi / 4.d0
                r = lo + (hi - lo) * sin(theta) ** 2
                jac = (hi - lo) * sin(2.d0 * theta) * pi / 4.d0
                mu = sqrt(max(0.d0, 1.d0 - r * r))
                blocked = arc_union(r, n, d, p, phi)
                total = total + gw(m) * 2.d0 * r * rv_transit_intensity(law, ld_coeff, mu) * blocked * jac
            enddo
        enddo
        value = max(0.d0, min(1.d0, 1.d0 - total / norm))
    end function

    real(8) function arc_union(r, n, d, p, phi) result(fraction)
        integer, intent(in) :: n
        real(8), intent(in) :: r, d(n), p(n), phi(n)
        real(8) :: starts(18), ends(18), half, centre, a, b, tmp, lo, hi, length
        integer :: k, l, ns
        ns = 0
        fraction = 0.d0
        do k = 1, n
            if (p(k) >= r + d(k)) then
                fraction = 1.d0
                return
            endif
            if (d(k) >= r + p(k) .or. r >= d(k) + p(k)) then
                cycle
            endif
            half = acos(max( -1.d0, min(1.d0, (r * r + d(k) ** 2 - p(k) ** 2) / (2.d0 * r * d(k)))))
            centre = modulo(phi(k), 2.d0 * pi)
            a = centre - half
            b = centre + half
            if (a < 0.d0) then
                ns = ns + 1
                starts(ns) = a + 2.d0 * pi
                ends(ns) = 2.d0 * pi
                a = 0.d0
            endif
            if (b > 2.d0 * pi) then
                ns = ns + 1
                starts(ns) = 0.d0
                ends(ns) = b - 2.d0 * pi
                b = 2.d0 * pi
            endif
            ns = ns + 1
            starts(ns) = a
            ends(ns) = b
        enddo
        if (ns == 0) then
            return
        endif
        do k = 2, ns
            a = starts(k)
            b = ends(k)
            l = k - 1
            do while (l >= 1)
                if (starts(l) <= a) then
                    exit
                endif
                starts(l + 1) = starts(l)
                ends(l + 1) = ends(l)
                l = l - 1
            enddo
            starts(l + 1) = a
            ends(l + 1) = b
        enddo
        length = 0.d0
        lo = starts(1)
        hi = ends(1)
        do k = 2, ns
            if (starts(k) > hi) then
                length = length + hi - lo
                lo = starts(k)
                hi = ends(k)
            else
                hi = max(hi, ends(k))
            endif
        enddo
        fraction = (length + hi - lo) / (2.d0 * pi)
    end function
end subroutine rv_transit_disk

! Newtonian N-body model at sorted elapsed times (days from RV epoch).
! Elements are P,e,omega,M(epoch),inclination,node; masses in solar units.
! Planets must be in increasing-period Jacobi order. No data or fitting here.
subroutine rv_transit_nbody(times, dataset, elements, planet_mass, radius_ratio, &
        stellar_mass, stellar_radius, ld_laws, set_parameters, nquad, step_days, tolerance, max_steps, &
        rv, flux, model_flux, jitter, planet_radius, status, nobs, npl)
    implicit none
    integer, intent(in) :: nobs, npl, nquad, max_steps, dataset(nobs), ld_laws(60)
    real(8), intent(in) :: times(nobs), elements(npl, 6), planet_mass(npl), radius_ratio(npl)
    real(8), intent(in) :: stellar_mass, stellar_radius, set_parameters(60, 6), step_days, tolerance
    real(8), intent(out) :: rv(nobs), flux(nobs), model_flux(nobs), jitter(nobs), planet_radius(npl)
    integer, intent(out) :: status
    real(8) :: rv_parts(nobs, npl)
    call rv_transit_nbody_parts(times, dataset, elements, planet_mass, radius_ratio, &
        stellar_mass, stellar_radius, ld_laws, set_parameters, nquad, &
        step_days, tolerance, max_steps, rv, flux, &
        model_flux, jitter, planet_radius, rv_parts, status, &
        nobs, npl)
end subroutine rv_transit_nbody

subroutine rv_transit_nbody_parts(times, dataset, elements, planet_mass, radius_ratio, &
        stellar_mass, stellar_radius, ld_laws, set_parameters, nquad, step_days, tolerance, max_steps, &
        rv, flux, model_flux, jitter, planet_radius, rv_parts, status, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: nobs, npl, nquad, max_steps, dataset(nobs), ld_laws(60)
    real(8), intent(in) :: times(nobs), elements(npl, 6), planet_mass(npl), radius_ratio(npl)
    real(8), intent(in) :: stellar_mass, stellar_radius, set_parameters(60, 6), step_days, tolerance
    real(8), intent(out) :: rv(nobs), flux(nobs), model_flux(nobs), jitter(nobs), planet_radius(npl)
    real(8), intent(out) :: rv_parts(nobs, npl)
    integer, intent(out) :: status
    call rv_transit_nbody_core( &
        times, dataset, elements, planet_mass, radius_ratio, &
        stellar_mass, stellar_radius, ld_laws, set_parameters, nquad, &
        step_days, tolerance, max_steps, 0, rv, &
        flux, model_flux, jitter, planet_radius, rv_parts, &
        status, nobs, npl)
end subroutine rv_transit_nbody_parts

subroutine rv_transit_nbody_ttvfast_parts(times, dataset, elements, planet_mass, radius_ratio, &
        stellar_mass, stellar_radius, ld_laws, set_parameters, nquad, step_days, tolerance, max_steps, &
        rv, flux, model_flux, jitter, planet_radius, rv_parts, status, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: nobs, npl, nquad, max_steps, dataset(nobs), ld_laws(60)
    real(8), intent(in) :: times(nobs), elements(npl, 6), planet_mass(npl), radius_ratio(npl)
    real(8), intent(in) :: stellar_mass, stellar_radius, set_parameters(60, 6), step_days, tolerance
    real(8), intent(out) :: rv(nobs), flux(nobs), model_flux(nobs), jitter(nobs), planet_radius(npl)
    real(8), intent(out) :: rv_parts(nobs, npl)
    integer, intent(out) :: status
    call rv_transit_nbody_core( &
        times, dataset, elements, planet_mass, radius_ratio, &
        stellar_mass, stellar_radius, ld_laws, set_parameters, nquad, &
        step_days, tolerance, max_steps, 1, rv, &
        flux, model_flux, jitter, planet_radius, rv_parts, &
        status, nobs, npl)
end subroutine rv_transit_nbody_ttvfast_parts

subroutine rv_transit_nbody_core(times, dataset, elements, planet_mass, radius_ratio, &
        stellar_mass, stellar_radius, ld_laws, set_parameters, nquad, step_days, tolerance, max_steps, &
        jacobi_mode, rv, flux, model_flux, jitter, planet_radius, rv_parts, status, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: jacobi_mode
    integer, intent(in) :: nobs, npl, nquad, max_steps, dataset(nobs), ld_laws(60)
    real(8), intent(in) :: times(nobs), elements(npl, 6), planet_mass(npl), radius_ratio(npl)
    real(8), intent(in) :: stellar_mass, stellar_radius, set_parameters(60, 6), step_days, tolerance
    real(8), intent(out) :: rv(nobs), flux(nobs), model_flux(nobs), jitter(nobs), planet_radius(npl)
    real(8), intent(out) :: rv_parts(nobs, npl)
    integer, intent(out) :: status
    real(8), parameter :: pi = 3.1415926535897932384626433832795d0
    real(8), parameter :: day = 86400.d0, gsun = 1.32712440018d20, rsun = 6.957d8
    real(8) :: gm(10), inner(9), semiaxis(9), initial(10, 6), state(10, 6), jacobi(6, 10), ybs(6, 4106)
    real(8) :: xb(10), yb(10), zb(10), vx(10), vy(10), vz(10), msys, msum
    real(8) :: gx(nquad), gw(nquad), norms(60), ld_coeff(4), step, clock, target, h, previous, rstar
    real(8) :: distances(9), sizes(9), angles(9), xx, yy, zz, separation
    integer :: i, j, d, n, nbod, work
    status = 1
    rv_parts = 0.d0
    rv = 0.d0
    flux = 1.d0
    model_flux = 1.d0
    jitter = 0.d0
    planet_radius = 0.d0
    if (nobs < 0 .or. npl < 0 .or. npl > 9 .or. nquad < 16 .or. nquad > 1024 .or. max_steps < 1) then
        return
    endif
    if (.not.all(ieee_is_finite(times)) .or. .not.all(ieee_is_finite(elements))) then
        return
    endif
    if (.not.all(ieee_is_finite(planet_mass)) .or. .not.all(ieee_is_finite(radius_ratio))) then
        return
    endif
    if (.not.all(ieee_is_finite(set_parameters))) then
        return
    endif
    if (.not.all(ieee_is_finite([stellar_mass, stellar_radius, step_days, tolerance]))) then
        return
    endif
    if (stellar_mass <= 0.d0 .or. stellar_radius <= 0.d0 .or. step_days <= 0.d0) then
        return
    endif
    if (tolerance < 1.d-15 .or. tolerance > 1.d-3) then
        return
    endif
    if (any(dataset < 1) .or. any(dataset > 60) .or. any(set_parameters(:, 2) < 0.d0)) then
        return
    endif
    if (any(planet_mass < 0.d0) .or. any(radius_ratio < 0.d0)) then
        return
    endif
    if (any(elements(:, 1) <= 0.d0) .or. any(elements(:, 2) < 0.d0) .or. any(elements(:, 2) >= 1.d0)) then
        return
    endif
    if (any(elements(:, 5) < 0.d0) .or. any(elements(:, 5) > 180.d0)) then
        return
    endif
    do j = 2, npl
        if (elements(j, 1) < elements(j - 1, 1)) then
            return
        endif
    enddo
    do i = 2, nobs
        if (times(i) < times(i - 1)) then
            return
        endif
    enddo
    call rv_transit_quadrature(nquad, gx, gw)
    do d = 1, 60
        ld_coeff = set_parameters(d, 3:6)
        call rv_transit_profile(ld_laws(d), ld_coeff, norms(d), status)
        if (status /= 0) then
            return
        endif
    enddo
    status = 1
    rstar = stellar_radius * rsun
    planet_radius = radius_ratio * stellar_radius
    gm = 0.d0
    gm(1) = stellar_mass * gsun
    msum = gm(1)
    nbod = npl + 1
    step = step_days * day
    do j = 1, npl
        gm(j + 1) = planet_mass(j) * gsun
        msum = msum + gm(j + 1)
        inner(j) = msum
        ! TTVFast input_flag=0 uses GMstar * eta_j/eta_(j-1),
        ! not the standard osculating Jacobi GM=eta_j. Use it for BOTH
        ! the initial axis and initial velocity; forces remain Newtonian.
        if (jacobi_mode == 1) then
            inner(j) = gm(1) * msum / (msum - gm(j + 1))
        endif
        semiaxis(j) = (inner(j) * (elements(j, 1) * day / (2.d0 * pi)) ** 2) ** (1.d0 / 3.d0)
        if (semiaxis(j) * (1.d0 - elements(j, 2)) <= rstar) then
            return
        endif
        step = min(step, elements(j, 1) * day * (1.d0 - elements(j, 2)) ** 1.5d0 &
 / sqrt(1.d0 + elements(j, 2)) / 32.d0)
    enddo
    initial = 0.d0
    state = 0.d0
    ybs = 0.d0
    if (npl > 0) then
        call kepler_state(0.d0, jacobi)
        initial = transpose(jacobi)
        if (status == 2) then
            return
        endif
        call coord_j2h(nbod, gm, initial(:, 1), initial(:, 2), initial(:, 3), &
            initial(:, 4), initial(:, 5), initial(:, 6), state(:, 1), state(:, 2), &
            state(:, 3), state(:, 4), state(:, 5), state(:, 6))
        call coord_h2b(nbod, gm, state(:, 1), state(:, 2), state(:, 3), &
            state(:, 4), state(:, 5), state(:, 6), xb, yb, zb, vx, vy, vz, msys)
        do j = 1, nbod
            ybs(:, j) = [xb(j), yb(j), zb(j), vx(j), vy(j), vz(j)]
        enddo
    endif
    clock = 0.d0
    work = 0
    do i = 1, nobs
        target = times(i) * day
        do while (npl > 0 .and. abs(target - clock) > max(1.d-8, abs(target) * 2.d-15))
            work = work + 1
            if (work > max_steps) then
                status = 4
                return
            endif
            h = sign(min(step, abs(target - clock)), target - clock)
            previous = clock
            call bs_int_pl(nbod, 0, gm, 0.d0, 0.d0, clock, h, ybs, tolerance)
            if (.not.all(ieee_is_finite(ybs(:, 1:nbod))) .or. .not.ieee_is_finite(clock)) then
                status = 5
                return
            endif
            if (clock == previous .or. (clock - previous) * (target - previous) <= 0.d0) then
                status = 5
                return
            endif
        enddo
        d = dataset(i)
        n = 0
        ld_coeff = set_parameters(d, 3:6)
        rv(i) = -ybs(6, 1)
        do j = 1, npl
            rv_parts(i, j) = gm(j + 1) * (ybs(6, j + 1) - ybs(6, 1)) / sum(gm(1:nbod))
        enddo
        do j = 1, npl
            xx = (ybs(1, j + 1) - ybs(1, 1)) / rstar
            yy = (ybs(2, j + 1) - ybs(2, 1)) / rstar
            zz = ybs(3, j + 1) - ybs(3, 1)
            if (zz <= 0.d0 .or. radius_ratio(j) == 0.d0) then
                cycle
            endif
            separation = sqrt(xx * xx + yy * yy)
            if (separation >= 1.d0 + radius_ratio(j)) then
                cycle
            endif
            n = n + 1
            distances(n) = separation
            sizes(n) = radius_ratio(j)
            angles(n) = atan2(yy, xx)
        enddo
        call rv_transit_disk(n, distances(1:n), sizes(1:n), angles(1:n), &
            ld_laws(d), ld_coeff, nquad, gx, gw, norms(d), flux(i))
        model_flux(i) = flux(i) - set_parameters(d, 1)
        jitter(i) = set_parameters(d, 2)
    enddo
    status = 0
contains
    subroutine kepler_state(t, s)
        real(8), intent(in) :: t
        real(8), intent(out) :: s(6, 10)
        real(8) :: eccentricity, inc, node, omega, anomaly, axis, gm_inner
        real(8) :: E, lo, hi, f, trial, den, x, y, vx, vy, sq, cp, sp, co, so, ci, si
        real(8) :: d1(3), d2(3)
        integer :: p, k
        s = 0.d0
        do p = 1, npl
            eccentricity = elements(p, 2)
            omega = elements(p, 3) * pi / 180.d0
            anomaly = modulo(elements(p, 4) * pi / 180.d0 + 2.d0 * pi * t / (elements(p, 1) * day), 2.d0 * pi)
            inc = elements(p, 5) * pi / 180.d0
            node = elements(p, 6) * pi / 180.d0
            axis = semiaxis(p)
            gm_inner = inner(p)
            anomaly = modulo(anomaly + pi, 2.d0 * pi) - pi
            lo = -pi
            hi = pi
            E = anomaly
            do k = 1, 100
                f = E - eccentricity * sin(E) - anomaly
                if (abs(f) < 2.d-15) then
                    exit
                endif
                if (f < 0.d0) then
                    lo = E
                else
                    hi = E
                endif
                trial = E - f / (1.d0 - eccentricity * cos(E))
                if (trial <= lo .or. trial >= hi) then
                    trial = 0.5d0 * (lo + hi)
                endif
                E = trial
            enddo
            if (k > 100) then
                status = 2
                return
            endif
            ! Direct cos is essential at conjunction: recovering cos from
            ! sqrt(1-sin**2), as in the legacy helper, loses timing precision.
            cp = cos(omega)
            sp = sin(omega)
            co = cos(node)
            so = sin(node)
            ci = cos(inc)
            si = sin(inc)
            d1 = [cp * co - sp * so * ci, cp * so + sp * co * ci, sp * si]
            d2 = [ -sp * co - cp * so * ci, -sp * so + cp * co * ci, cp * si]
            sq = sqrt(1.d0 - eccentricity ** 2)
            den = 1.d0 - eccentricity * cos(E)
            x = axis * (cos(E) - eccentricity)
            y = axis * sq * sin(E)
            vx = -sqrt(gm_inner / axis) * sin(E) / den
            vy = sqrt(gm_inner / axis) * sq * cos(E) / den
            s(1:3, p + 1) = d1 * x + d2 * y
            s(4:6, p + 1) = d1 * vx + d2 * vy
        enddo
    end subroutine

end subroutine rv_transit_nbody_core

! Keplerian phase parameterization matching batman's primary-transit convention.
! t0 is the nominal f=pi/2-omega conjunction, not a numerical minimum of sky separation.
! mode 0: M0 -> next nominal conjunction at/after epoch; mode 1: t0 -> M0(epoch).
subroutine rv_transit_phase(period, ecc, omega, m0_input, epoch, t0_input, mode, &
        mean_anomaly, transit_epoch, status, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: npl, mode
    real(8), intent(in) :: period(npl), ecc(npl), omega(npl), m0_input(npl), epoch, t0_input(npl)
    real(8), intent(out) :: mean_anomaly(npl), transit_epoch(npl)
    integer, intent(out) :: status
    real(8), parameter :: pi = 3.1415926535897932384626433832795d0
    real(8) :: f, ea, mc, ma, elapsed
    integer :: j
    status = 1
    mean_anomaly = 0.d0
    transit_epoch = 0.d0
    if (npl < 0 .or. npl > 9 .or. mode < 0 .or. mode > 1) then
        return
    endif
    if (.not.ieee_is_finite(epoch)) then
        return
    endif
    if (.not.all(ieee_is_finite(period)) .or. .not.all(ieee_is_finite(ecc))) then
        return
    endif
    if (.not.all(ieee_is_finite(omega)) .or. .not.all(ieee_is_finite(m0_input))) then
        return
    endif
    if (mode == 1 .and. .not.all(ieee_is_finite(t0_input))) then
        return
    endif
    if (any(period <= 0.d0) .or. any(ecc < 0.d0) .or. any(ecc >= 1.d0)) then
        return
    endif
    do j = 1, npl
        f = pi / 2.d0 - omega(j) * pi / 180.d0
        ea = 2.d0 * atan2(sqrt(1.d0 - ecc(j)) * sin(f / 2.d0), sqrt(1.d0 + ecc(j)) * cos(f / 2.d0))
        mc = modulo(ea - ecc(j) * sin(ea), 2.d0 * pi)
        if (mode == 1) then
            elapsed = modulo(epoch - t0_input(j), period(j))
            ma = modulo(mc + 2.d0 * pi * elapsed / period(j), 2.d0 * pi)
            transit_epoch(j) = t0_input(j)
        else
            ma = modulo(m0_input(j) * pi / 180.d0, 2.d0 * pi)
            transit_epoch(j) = epoch + modulo(mc - ma, 2.d0 * pi) * period(j) / (2.d0 * pi)
        endif
        mean_anomaly(j) = ma * 180.d0 / pi
    enddo
    status = 0
end subroutine rv_transit_phase

! Add phase selection without changing either established Keplerian entry signature.
subroutine rv_transit_phased_model(times, dataset, planets, stellar_radius, epoch, &
        ld_laws, set_parameters, exposure, samples, nquad, phase, t0_input, &
        rv, flux, model_flux, jitter, planet_radius, rv_parts, mean_anomaly, transit_epoch, status, nobs, npl)
    implicit none
    integer, intent(in) :: nobs, npl, nquad, phase, dataset(nobs), ld_laws(60), samples(60)
    real(8), intent(in) :: times(nobs), planets(npl, 9), stellar_radius, epoch
    real(8), intent(in) :: set_parameters(60, 6), exposure(60), t0_input(npl)
    real(8), intent(out) :: rv(nobs), flux(nobs), model_flux(nobs), jitter(nobs), planet_radius(npl)
    real(8), intent(out) :: rv_parts(nobs, npl), mean_anomaly(npl), transit_epoch(npl)
    integer, intent(out) :: status
    real(8) :: phased_planets(npl, 9)
    rv = 0.d0
    flux = 1.d0
    model_flux = 1.d0
    jitter = 0.d0
    planet_radius = 0.d0
    rv_parts = 0.d0
    call rv_transit_phase(planets(:, 2), planets(:, 3), planets(:, 4), planets(:, 5), epoch, &
        t0_input, phase, mean_anomaly, transit_epoch, status, npl)
    if (status /= 0) then
        return
    endif
    phased_planets = planets
    phased_planets(:, 5) = mean_anomaly
    call rv_transit_model_parts(times, dataset, phased_planets, stellar_radius, epoch, &
        ld_laws, set_parameters, exposure, samples, nquad, rv, flux, model_flux, jitter, planet_radius, &
            rv_parts, status, nobs, npl)
end subroutine rv_transit_phased_model

! Carlson symmetric integrals, using duplication and the small-deviation
! expansions in NIST DLMF 19.36 (degree-five truncation, deviations < 0.001).
! These routines implement the mathematical identities directly; no external
! transit package is called. Arguments here are nonnegative, with z,p > 0.
subroutine rv_carlson_rf_rd(xin, yin, zin, rf, rd)
    implicit none
    real(8), intent(in) :: xin, yin, zin
    real(8), intent(out) :: rf, rd
    real(8) :: x, y, z, sx, sy, sz, lam, mean, dx, dy, dz, acc, scale, e2, e3, ea, eb, ec, ed, ee
    integer :: k
    x = xin
    y = yin
    z = zin
    acc = 0.d0
    scale = 1.d0
    do k = 1, 64
        mean = (x + y + 3.d0 * z) / 5.d0
        dx = (mean - x) / mean
        dy = (mean - y) / mean
        dz = (mean - z) / mean
        if (max(abs(dx), abs(dy), abs(dz)) < 1.d-3) then
            exit
        endif
        sx = sqrt(x)
        sy = sqrt(y)
        sz = sqrt(z)
        lam = sx * sy + sx * sz + sy * sz
        acc = acc + scale / (sz * (z + lam))
        scale = scale / 4.d0
        x = (x + lam) / 4.d0
        y = (y + lam) / 4.d0
        z = (z + lam) / 4.d0
    enddo
    ea = dx * dy
    eb = dz * dz
    ec = ea - eb
    ed = ea - 6.d0 * eb
    ee = ed + 2.d0 * ec
    rd = 3.d0 * acc + scale * (1.d0 + ed * ( -3.d0 / 14.d0 + 9.d0 * ed / 88.d0 - 9.d0 * dz * ee / 52.d0) &
 + dz * (ee / 6.d0 + dz * ( -9.d0 * ec / 22.d0 + 3.d0 * dz * ea / 26.d0))) / (mean * sqrt(mean))
    mean = (x + y + z) / 3.d0
    dx = (mean - x) / mean
    dy = (mean - y) / mean
    dz = (mean - z) / mean
    e2 = dx * dy - dz * dz
    e3 = dx * dy * dz
    rf = (1.d0 - e2 / 10.d0 + e3 / 14.d0 + e2 * e2 / 24.d0 - 3.d0 * e2 * e3 / 44.d0) / sqrt(mean)
end subroutine rv_carlson_rf_rd

function rv_carlson_rc(x, y) result(value)
    implicit none
    real(8) :: value
    real(8), intent(in) :: x, y
    real(8) :: a
    if (x < y) then
        a = sqrt(y - x)
        value = atan2(a, sqrt(x)) / a
    else if (x > y) then
        a = sqrt((x - y) / x)
        if (a < 0.01d0) then
            value = (1.d0 + a * a * (1.d0 / 3.d0 + a * a * (1.d0 / 5.d0 + a * a * (1.d0 / 7.d0 + a * a / 9.d0)))) / sqrt(x)
        else
            value = log((sqrt(x) + sqrt(x - y)) / sqrt(y)) / sqrt(x - y)
        endif
    else
        value = 1.d0 / sqrt(x)
    endif
end function rv_carlson_rc

function rv_carlson_rj(xin, yin, zin, pin) result(value)
    implicit none
    real(8) :: value
    real(8), intent(in) :: xin, yin, zin, pin
    real(8) :: x, y, z, p, sx, sy, sz, lam, alpha, beta, mean, dx, dy, dz, dp, acc, scale
    real(8) :: ea, eb, ec, ed, ee, rv_carlson_rc
    integer :: k
    external :: rv_carlson_rc
    x = xin
    y = yin
    z = zin
    p = pin
    acc = 0.d0
    scale = 1.d0
    do k = 1, 64
        mean = (x + y + z + 2.d0 * p) / 5.d0
        dx = (mean - x) / mean
        dy = (mean - y) / mean
        dz = (mean - z) / mean
        dp = (mean - p) / mean
        if (max(abs(dx), abs(dy), abs(dz), abs(dp)) < 1.d-3) then
            exit
        endif
        sx = sqrt(x)
        sy = sqrt(y)
        sz = sqrt(z)
        lam = sx * sy + sx * sz + sy * sz
        alpha = (p * (sx + sy + sz) + sx * sy * sz) ** 2
        beta = p * (p + lam) ** 2
        acc = acc + scale * rv_carlson_rc(alpha, beta)
        scale = scale / 4.d0
        x = (x + lam) / 4.d0
        y = (y + lam) / 4.d0
        z = (z + lam) / 4.d0
        p = (p + lam) / 4.d0
    enddo
    ea = dx * (dy + dz) + dy * dz
    eb = dx * dy * dz
    ec = dp * dp
    ed = ea - 3.d0 * ec
    ee = eb + 2.d0 * dp * (ea - ec)
    value = 3.d0 * acc + scale * (1.d0 + ed * ( -3.d0 / 14.d0 + 9.d0 * ed / 88.d0 - 9.d0 * ee / 52.d0) &
 + eb * (1.d0 / 6.d0 + dp * ( -3.d0 / 11.d0 + 3.d0 * dp / 26.d0)) &
 + dp * ea * (1.d0 / 3.d0 - 3.d0 * dp / 22.d0) - dp * ec / 3.d0) / (mean * sqrt(mean))
end function rv_carlson_rj

! Single-disk uniform/linear/quadratic occultation via analytic disk moments.
! Mandel & Agol 2002, section 4 and table 1; elliptic integrals use Carlson
! symmetric forms (DLMF 19.25). Near ill-conditioned contacts, return ok=false
! so the established annular integration can evaluate the same physical model.
subroutine rv_transit_quadratic(separation, radius, u, v, flux, ok)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real(8), intent(in) :: separation, radius, u, v
    real(8), intent(out) :: flux
    logical, intent(out) :: ok
    real(8), parameter :: pi = 3.1415926535897932384626433832795d0
    real(8) :: z, p, a, b, c, m, n, ek, ee, ep, rd, area, moment_mu, moment_r2, norm
    real(8) :: angle_star, angle_planet, triangle, rf, rv_carlson_rj
    external :: rv_carlson_rj
    z = abs(separation)
    p = radius
    norm = 1.d0 - u / 3.d0 - v / 6.d0
    flux = 1.d0
    ok = .true.
    if (p == 0.d0 .or. z >= 1.d0 + p) then
        return
    endif
    if (p >= 1.d0 .and. z <= p - 1.d0) then
        flux = 0.d0
        return
    endif
    if (p > 2.d0) then
        ok = .false.
        return
    endif
    if (z == 0.d0) then
        area = p * p
        moment_mu = 2.d0 / 3.d0 * (1.d0 - (1.d0 - p * p) ** 1.5d0)
        moment_r2 = p ** 4 / 2.d0
    else
        a = (z - p) ** 2
        b = (z + p) ** 2
        c = p * p - z * z
        if (z + p <= 1.d0) then
            area = p * p
            moment_r2 = p * p * (p * p + 2.d0 * z * z) / 2.d0
        else
            angle_star = acos(max( -1.d0, min(1.d0, (1.d0 + z * z - p * p) / (2.d0 * z))))
            angle_planet = acos(max( -1.d0, min(1.d0, (p * p + z * z - 1.d0) / (2.d0 * p * z))))
            triangle = sqrt(max(0.d0, (1.d0 - a) * (b - 1.d0)))
            area = (p * p * angle_planet + angle_star - triangle / 2.d0) / pi
            moment_r2 = (angle_star + p * p * (p * p + 2.d0 * z * z) * angle_planet &
 - (1.d0 + 5.d0 * p * p + z * z) * triangle / 4.d0) / (2.d0 * pi)
        endif
        if (z + p == 1.d0) then
            moment_mu = 2.d0 / (3.d0 * pi) * acos(1.d0 - 2.d0 * p) &
 - 4.d0 / (9.d0 * pi) * sqrt(p * (1.d0 - p)) * (3.d0 + 2.d0 * p - 8.d0 * p * p)
        else if (z == p) then
            if (p == 0.5d0) then
                moment_mu = 1.d0 / 3.d0 - 4.d0 / (9.d0 * pi)
            else
                m = min(4.d0 * p * p, 1.d0 / (4.d0 * p * p))
                call rv_carlson_rf_rd(0.d0, 1.d0 - m, 1.d0, ek, rd)
                ee = ek - m * rd / 3.d0
                if (p < 0.5d0) then
                    moment_mu = 1.d0 / 3.d0 + 2.d0 / (9.d0 * pi) * &
                        (4.d0 * (2.d0 * p * p - 1.d0) * ee + (1.d0 - 4.d0 * p * p) * ek)
                else
                    moment_mu = 1.d0 / 3.d0 + 16.d0 * p / (9.d0 * pi) * (2.d0 * p * p - 1.d0) * ee &
 - (32.d0 * p ** 4 - 20.d0 * p * p + 3.d0) * ek / (9.d0 * pi * p)
                endif
            endif
        else
            if (p < 1.d-4 .or. abs(z - p) < 1.d-5 * max(1.d0, p) .or. &
                abs(z + p - 1.d0) < 1.d-7 .or. abs(z - abs(1.d0 - p)) < 1.d-7 .or. 1.d0 + p - z < 1.d-7) then
                ok = .false.
                return
            endif
            if (b < 1.d0) then
                m = (b - a) / (1.d0 - a)
                n = 1.d0 - b / a
            else
                m = (1.d0 - a) / (b - a)
                n = 1.d0 - 1.d0 / a
            endif
            if (m < 0.d0 .or. m >= 1.d0) then
                ok = .false.
                return
            endif
            call rv_carlson_rf_rd(0.d0, 1.d0 - m, 1.d0, ek, rd)
            ee = ek - m * rd / 3.d0
            rf = rv_carlson_rj(0.d0, 1.d0 - m, 1.d0, 1.d0 - n)
            ep = ek + n * rf / 3.d0
            if (b < 1.d0) then
                moment_mu = 2.d0 / (9.d0 * pi * sqrt(1.d0 - a)) * &
                    ((1.d0 - 5.d0 * z * z + p * p + c * c) * ek &
                    + (1.d0 - a) * (z * z + 7.d0 * p * p - 4.d0) * ee - 3.d0 * c * ep / a)
            else
                moment_mu = 1.d0 / (9.d0 * pi * sqrt(p * z)) * &
                    (((1.d0 - b) * (2.d0 * b + a - 3.d0) - 3.d0 * c * (b - 2.d0)) * ek &
 + (b - a) * (z * z + 7.d0 * p * p - 4.d0) * ee - 3.d0 * c * ep / a)
            endif
            if (z < p) then
                moment_mu = moment_mu + 2.d0 / 3.d0
            endif
        endif
    endif
    flux = 1.d0 - ((1.d0 - u - 2.d0 * v) * area + (u + 2.d0 * v) * moment_mu + v * moment_r2) / norm
    ok = ieee_is_finite(flux) .and. flux >= -1.d-10 .and. flux <= 1.d0 + 1.d-10
    if (ok) then
        flux = max(0.d0, min(1.d0, flux))
    endif
end subroutine rv_transit_quadratic


! Optional trajectory output for transit-event searches; legacy model paths unchanged.
subroutine rv_transit_geometry(times, elements, planet_mass, scaled_axis, stellar_mass, stellar_radius, &
        mode, step_days, tolerance, max_steps, geometry, status, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: nobs, npl, mode, max_steps
    real(8), intent(in) :: times(nobs), elements(npl, 6), planet_mass(npl), scaled_axis(npl)
    real(8), intent(in) :: stellar_mass, stellar_radius, step_days, tolerance
    real(8), intent(out) :: geometry(nobs, npl, 6)
    integer, intent(out) :: status
    call rv_transit_geometry_core( &
        times, elements, planet_mass, scaled_axis, stellar_mass, &
        stellar_radius, mode, step_days, tolerance, max_steps, &
        0, geometry, status, nobs, npl)
end subroutine rv_transit_geometry

subroutine rv_transit_geometry_ttvfast(times, elements, planet_mass, scaled_axis, stellar_mass, stellar_radius, &
        mode, step_days, tolerance, max_steps, geometry, status, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: nobs, npl, mode, max_steps
    real(8), intent(in) :: times(nobs), elements(npl, 6), planet_mass(npl), scaled_axis(npl)
    real(8), intent(in) :: stellar_mass, stellar_radius, step_days, tolerance
    real(8), intent(out) :: geometry(nobs, npl, 6)
    integer, intent(out) :: status
    call rv_transit_geometry_core( &
        times, elements, planet_mass, scaled_axis, stellar_mass, &
        stellar_radius, mode, step_days, tolerance, max_steps, &
        1, geometry, status, nobs, npl)
end subroutine rv_transit_geometry_ttvfast

subroutine rv_transit_geometry_core(times, elements, planet_mass, scaled_axis, stellar_mass, stellar_radius, &
        mode, step_days, tolerance, max_steps, jacobi_mode, geometry, status, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: jacobi_mode
    integer, intent(in) :: nobs, npl, mode, max_steps
    real(8), intent(in) :: times(nobs), elements(npl, 6), planet_mass(npl), scaled_axis(npl)
    real(8), intent(in) :: stellar_mass, stellar_radius, step_days, tolerance
    real(8), intent(out) :: geometry(nobs, npl, 6)
    integer, intent(out) :: status
    real(8), parameter :: pi = 3.1415926535897932384626433832795d0
    real(8), parameter :: day = 86400.d0, gsun = 1.32712440018d20, rsun = 6.957d8
    real(8) :: gm(10), inner(9), semiaxis(9), initial(10, 6), state(10, 6), jacobi(6, 10), ybs(6, 4106)
    real(8) :: xb(10), yb(10), zb(10), vx(10), vy(10), vz(10), msys, msum
    real(8) :: step, clock, target, h, previous, rstar
    integer :: i, j, nbod, work
    status = 1
    geometry = 0.d0
    if (nobs < 1 .or. npl < 1 .or. npl > 9 .or. max_steps < 1) then
        return
    endif
    if (mode < 0 .or. mode > 1) then
        return
    endif
    if (.not.all(ieee_is_finite(times)) .or. .not.all(ieee_is_finite(elements))) then
        return
    endif
    if (.not.all(ieee_is_finite(planet_mass)) .or. .not.all(ieee_is_finite(scaled_axis))) then
        return
    endif
    if (.not.all(ieee_is_finite([stellar_mass, stellar_radius, step_days, tolerance]))) then
        return
    endif
    if (stellar_mass <= 0.d0 .or. stellar_radius <= 0.d0 .or. step_days <= 0.d0) then
        return
    endif
    if (tolerance < 1.d-15 .or. tolerance > 1.d-3) then
        return
    endif
    if (any(planet_mass < 0.d0) .or. any(scaled_axis <= 0.d0)) then
        return
    endif
    if (any(elements(:, 1) <= 0.d0) .or. any(elements(:, 2) < 0.d0) .or. any(elements(:, 2) >= 1.d0)) then
        return
    endif
    do i = 2, nobs
        if (times(i) < times(i - 1)) then
            return
        endif
    enddo
    rstar = stellar_radius * rsun
    gm = 0.d0
    gm(1) = stellar_mass * gsun
    msum = gm(1)
    nbod = npl + 1
    step = step_days * day
    do j = 1, npl
        gm(j + 1) = planet_mass(j) * gsun
        msum = msum + gm(j + 1)
        inner(j) = msum
        ! TTVFast input_flag=0 uses GMstar * eta_j/eta_(j-1),
        ! not the standard osculating Jacobi GM=eta_j. Use it for BOTH
        ! the initial axis and initial velocity; forces remain Newtonian.
        if (jacobi_mode == 1) then
            inner(j) = gm(1) * msum / (msum - gm(j + 1))
        endif
        semiaxis(j) = (inner(j) * (elements(j, 1) * day / (2.d0 * pi)) ** 2) ** (1.d0 / 3.d0)
        if (mode == 0) then
            semiaxis(j) = scaled_axis(j) * rstar
        endif
        if (semiaxis(j) * (1.d0 - elements(j, 2)) <= rstar) then
            return
        endif
        step = min(step, elements(j, 1) * day * (1.d0 - elements(j, 2)) ** 1.5d0 &
 / sqrt(1.d0 + elements(j, 2)) / 32.d0)
    enddo
    initial = 0.d0
    state = 0.d0
    ybs = 0.d0
    if (npl > 0) then
        call kepler_state(0.d0, jacobi)
        initial = transpose(jacobi)
        if (status == 2) then
            return
        endif
        call coord_j2h(nbod, gm, initial(:, 1), initial(:, 2), initial(:, 3), &
            initial(:, 4), initial(:, 5), initial(:, 6), state(:, 1), state(:, 2), &
            state(:, 3), state(:, 4), state(:, 5), state(:, 6))
        call coord_h2b(nbod, gm, state(:, 1), state(:, 2), state(:, 3), &
            state(:, 4), state(:, 5), state(:, 6), xb, yb, zb, vx, vy, vz, msys)
        do j = 1, nbod
            ybs(:, j) = [xb(j), yb(j), zb(j), vx(j), vy(j), vz(j)]
        enddo
    endif
    clock = 0.d0
    work = 0
    do i = 1, nobs
        target = times(i) * day
        if (mode == 0) then
            call kepler_state(target, jacobi)
            if (status == 2) then
                return
            endif
            do j = 1, npl
                geometry(i, j, 1:3) = jacobi(1:3, j + 1) / rstar
                geometry(i, j, 4:6) = jacobi(4:6, j + 1) * day / rstar
            enddo
            cycle
        endif
        do while (npl > 0 .and. abs(target - clock) > max(1.d-8, abs(target) * 2.d-15))
            work = work + 1
            if (work > max_steps) then
                status = 4
                return
            endif
            h = sign(min(step, abs(target - clock)), target - clock)
            previous = clock
            call bs_int_pl(nbod, 0, gm, 0.d0, 0.d0, clock, h, ybs, tolerance)
            if (.not.all(ieee_is_finite(ybs(:, 1:nbod))) .or. .not.ieee_is_finite(clock)) then
                status = 5
                return
            endif
            if (clock == previous .or. (clock - previous) * (target - previous) <= 0.d0) then
                status = 5
                return
            endif
        enddo
        do j = 1, npl
            geometry(i, j, 1:3) = (ybs(1:3, j + 1) - ybs(1:3, 1)) / rstar
            geometry(i, j, 4:6) = (ybs(4:6, j + 1) - ybs(4:6, 1)) * day / rstar
        enddo
    enddo
    status = 0
contains
    subroutine kepler_state(t, s)
        real(8), intent(in) :: t
        real(8), intent(out) :: s(6, 10)
        real(8) :: eccentricity, inc, node, omega, anomaly, axis, gm_inner
        real(8) :: E, lo, hi, f, trial, den, x, y, vx, vy, sq, cp, sp, co, so, ci, si
        real(8) :: d1(3), d2(3)
        integer :: p, k
        s = 0.d0
        do p = 1, npl
            eccentricity = elements(p, 2)
            omega = elements(p, 3) * pi / 180.d0
            anomaly = modulo(elements(p, 4) * pi / 180.d0 + 2.d0 * pi * t / (elements(p, 1) * day), 2.d0 * pi)
            inc = elements(p, 5) * pi / 180.d0
            node = elements(p, 6) * pi / 180.d0
            axis = semiaxis(p)
            gm_inner = inner(p)
            anomaly = modulo(anomaly + pi, 2.d0 * pi) - pi
            lo = -pi
            hi = pi
            E = anomaly
            do k = 1, 100
                f = E - eccentricity * sin(E) - anomaly
                if (abs(f) < 2.d-15) then
                    exit
                endif
                if (f < 0.d0) then
                    lo = E
                else
                    hi = E
                endif
                trial = E - f / (1.d0 - eccentricity * cos(E))
                if (trial <= lo .or. trial >= hi) then
                    trial = 0.5d0 * (lo + hi)
                endif
                E = trial
            enddo
            if (k > 100) then
                status = 2
                return
            endif
            ! Direct cos is essential at conjunction: recovering cos from
            ! sqrt(1-sin**2), as in the legacy helper, loses timing precision.
            cp = cos(omega)
            sp = sin(omega)
            co = cos(node)
            so = sin(node)
            ci = cos(inc)
            si = sin(inc)
            d1 = [cp * co - sp * so * ci, cp * so + sp * co * ci, sp * si]
            d2 = [ -sp * co - cp * so * ci, -sp * so + cp * co * ci, cp * si]
            sq = sqrt(1.d0 - eccentricity ** 2)
            den = 1.d0 - eccentricity * cos(E)
            x = axis * (cos(E) - eccentricity)
            y = axis * sq * sin(E)
            vx = -2.d0 * pi * axis / (elements(p, 1) * day) * sin(E) / den
            vy = 2.d0 * pi * axis / (elements(p, 1) * day) * sq * cos(E) / den
            s(1:3, p + 1) = d1 * x + d2 * y
            s(4:6, p + 1) = d1 * vx + d2 * vy
        enddo
    end subroutine

end subroutine rv_transit_geometry_core

! Isolated instantaneous depth for a planet, per passband.
subroutine rv_transit_event_flux(distance, radius, law, coeff, nquad, flux, status, nobs)
    implicit none
    integer, intent(in) :: nobs, law, nquad
    real(8), intent(in) :: distance(nobs), radius, coeff(4)
    real(8), intent(out) :: flux(nobs)
    integer, intent(out) :: status
    real(8) :: gx(nquad), gw(nquad), norm, d(1), p(1), phi(1)
    integer :: i
    flux = 1.d0
    call rv_transit_profile(law, coeff, norm, status)
    if (status /= 0) then
        return
    endif
    call rv_transit_quadrature(nquad, gx, gw)
    p(1) = radius
    phi = 0.d0
    do i = 1, nobs
        d(1) = distance(i)
        call rv_transit_disk(1, d, p, phi, law, coeff, nquad, gx, gw, norm, flux(i))
    enddo
end subroutine rv_transit_event_flux

! Shared stellar density in kg/m^3, matching GUI get_aR_from_rho constants.
! Radius follows the same stellar GM used by the Newtonian integrator.
subroutine rv_transit_density(period, rho_star, stellar_mass, scaled_axis, stellar_radius, status, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: npl
    real(8), intent(in) :: period(npl), rho_star, stellar_mass
    real(8), intent(out) :: scaled_axis(npl), stellar_radius
    integer, intent(out) :: status
    real(8), parameter :: pi = 3.1415926535897932384626433832795d0, G = 6.67408d-11
    status = 1
    scaled_axis = 0.d0
    stellar_radius = 0.d0
    if (.not.all(ieee_is_finite(period))) then
        return
    endif
    if (.not.ieee_is_finite(rho_star) .or. .not.ieee_is_finite(stellar_mass)) then
        return
    endif
    if (rho_star <= 0.d0 .or. stellar_mass <= 0.d0 .or. any(period <= 0.d0)) then
        return
    endif
    scaled_axis = (G * rho_star * (period * 86400.d0) ** 2 / (3.d0 * pi)) ** (1.d0 / 3.d0)
    stellar_radius = (3.d0 * stellar_mass * 1.32712440018d20 / (4.d0 * pi * G * rho_star)) ** (1.d0 / 3.d0) / 6.957d8
    if (.not.all(ieee_is_finite(scaled_axis)) .or. .not.ieee_is_finite(stellar_radius)) then
        return
    endif
    status = 0
end subroutine rv_transit_density

! One trajectory, RV + transit observations, and normalized Gaussian likelihood.
! Sample/observation times are elapsed days from epoch. sample_owner maps exposure
! subsamples to original observation order; Python sorts only the expanded grid.
! kind=1 RV [m/s], kind=2 transit [normalized flux]. Dataset IDs remain 1..60.
subroutine rv_transit_likelihood(sample_time, sample_owner, data_time, dataset, kind, observed, uncertainty, &
    covariate, &
        planets, planet_mass, stellar_mass, stellar_radius, epoch, model_mode, jacobi_mode, phase_mode, t0_input, &
        ld_laws, transit_sets, rv_sets, baseline, rv_trend, nquad, step_days, tolerance, max_steps, &
        rv, flux, data_model, residual, variance, point_loglik, by_dataset, component_loglik, loglik, chi2, &
        planet_radius, rv_parts, mean_anomaly, transit_epoch, status, nsample, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: nsample, nobs, npl, model_mode, jacobi_mode, phase_mode, nquad, max_steps
    integer, intent(in) :: sample_owner(nsample), dataset(nobs), kind(nobs), ld_laws(60)
    real(8), intent(in) :: sample_time(nsample), data_time(nobs), observed(nobs), uncertainty(nobs), covariate(nobs)
    real(8), intent(in) :: planets(npl, 9), planet_mass(9), stellar_mass, stellar_radius, epoch, t0_input(9)
    real(8), intent(in) :: transit_sets(60, 6), rv_sets(60, 2), baseline(60, 3), rv_trend(2), step_days, tolerance
    real(8), intent(out) :: rv(nobs), flux(nobs), data_model(nobs), residual(nobs), variance(nobs), &
        point_loglik(nobs)
    real(8), intent(out) :: by_dataset(60, 2), component_loglik(2), chi2(2), planet_radius(9), rv_parts(nobs, npl)
    real(8), intent(out) :: mean_anomaly(9), transit_epoch(9)
    real(8), intent(out) :: loglik
    integer, intent(out) :: status
    real(8), parameter :: logtwopi = 1.837877066409345483560659472811d0
    real(8) :: local_planets(npl, 9), sample_rv(nsample), sample_flux(nsample), sample_shifted(nsample)
    real(8) :: sample_east(nsample, npl), sample_north(nsample, npl)
    real(8) :: sample_jitter(nsample), sample_parts(nsample, npl), radii(npl), exposure(60)
    real(8) :: compensation(60, 2), chi_comp(2), term, corrected, total, value, scatter, noise
    integer :: sample_dataset(nsample), counts(nobs), samples(60), i, d, k, j
    status = 6
    rv = 0.d0
    flux = 1.d0
    data_model = 0.d0
    residual = 0.d0
    variance = 0.d0
    point_loglik = 0.d0
    loglik = 0.d0
    by_dataset = 0.d0
    component_loglik = 0.d0
    chi2 = 0.d0
    planet_radius = 0.d0
    mean_anomaly = 0.d0
    transit_epoch = 0.d0
    rv_parts = 0.d0
    if (nobs < 1 .or. nsample < 1 .or. npl < 0 .or. npl > 9) then
        return
    endif
    if (model_mode < 0 .or. model_mode > 2 + 2 ** npl - 1 .or. jacobi_mode < 0 .or. jacobi_mode > 1) then
        return
    endif
    if (phase_mode < 0 .or. phase_mode > 1 .or. (model_mode >= 1 .and. phase_mode /= 0)) then
        return
    endif
    if (any(sample_owner < 1) .or. any(sample_owner > nobs)) then
        return
    endif
    if (any(dataset < 1) .or. any(dataset > 60) .or. any(kind < 1) .or. any(kind > 2)) then
        return
    endif
    if (.not.all(ieee_is_finite(sample_time)) .or. .not.all(ieee_is_finite(data_time))) then
        return
    endif
    if (.not.all(ieee_is_finite(observed)) .or. .not.all(ieee_is_finite(uncertainty))) then
        return
    endif
    if (.not.all(ieee_is_finite(covariate)) .or. any(uncertainty < 0.d0)) then
        return
    endif
    if (.not.all(ieee_is_finite(rv_sets)) .or. .not.all(ieee_is_finite(baseline))) then
        return
    endif
    if (.not.all(ieee_is_finite(rv_trend)) .or. .not.ieee_is_finite(epoch)) then
        return
    endif
    if (any(rv_sets(:, 2) < 0.d0) .or. any(baseline(:, 3) < 0.d0)) then
        return
    endif
    counts = 0
    do i = 1, nsample
        j = sample_owner(i)
        counts(j) = counts(j) + 1
        sample_dataset(i) = dataset(j)
    enddo
    if (any(counts == 0)) then
        return
    endif
    local_planets = planets
    if (npl > 0) then
        call rv_transit_phase(planets(:, 2), planets(:, 3), planets(:, 4), planets(:, 5), &
            epoch, t0_input(1:npl), phase_mode, mean_anomaly(1:npl), transit_epoch(1:npl), status, npl)
        if (status /= 0) then
            return
        endif
        local_planets(:, 5) = mean_anomaly(1:npl)
    endif
    ! RV-only scoring need not integrate stellar occultation at every sample.
    if (all(kind == 1)) then
        local_planets(:, 9) = 0.d0
    endif
    if (model_mode == 0 .or. npl == 0) then
        exposure = 0.d0
        samples = 1
        call rv_transit_model_parts(sample_time, sample_dataset, local_planets, stellar_radius, 0.d0, &
            ld_laws, transit_sets, exposure, samples, nquad, sample_rv, sample_flux, sample_shifted, &
            sample_jitter, radii, sample_parts, status, nsample, npl)
    else if (model_mode >= 2) then
        ! Mixed native RV likelihood. Photometry/timing require a separate
        ! mixed occultation model and are explicitly rejected at this boundary.
        if (any(kind /= 1)) return
        call mixed_orbit_model(sample_time, local_planets(:, 2:7), local_planets(:, 1), stellar_mass, &
            model_mode, step_days, tolerance, max_steps, jacobi_mode, sample_parts, &
            sample_east, sample_north, status, nsample, npl)
        sample_rv = sum(sample_parts, dim=2)
        sample_flux = 1.d0
        radii = 0.d0
    else
        call rv_transit_nbody_core(sample_time, sample_dataset, local_planets(:, 2:7), planet_mass(1:npl), &
            local_planets(:, 9), stellar_mass, stellar_radius, ld_laws, transit_sets, nquad, &
            step_days, tolerance, max_steps, jacobi_mode, sample_rv, sample_flux, sample_shifted, &
            sample_jitter, radii, sample_parts, status, nsample, npl)
    endif
    if (status /= 0) then
        return
    endif
    planet_radius(1:npl) = planets(:, 9) * stellar_radius
    flux = 0.d0
    do i = 1, nsample
        j = sample_owner(i)
        rv(j) = rv(j) + sample_rv(i) / counts(j)
        flux(j) = flux(j) + sample_flux(i) / counts(j)
        rv_parts(j, :) = rv_parts(j, :) + sample_parts(i, :) / counts(j)
    enddo
    compensation = 0.d0
    chi_comp = 0.d0
    status = 6
    do i = 1, nobs
        d = dataset(i)
        k = kind(i)
        rv(i) = rv(i) + rv_trend(1) * data_time(i) + rv_trend(2) * data_time(i) ** 2
        if (k == 1) then
            data_model(i) = rv(i) + rv_sets(d, 1)
            noise = rv_sets(d, 2)
        else
            value = flux(i) + baseline(d, 1) * covariate(i) + baseline(d, 2) * covariate(i) ** 2
            data_model(i) = value * baseline(d, 3) + 1.d0 - baseline(d, 3) - transit_sets(d, 1)
            noise = transit_sets(d, 2)
        endif
        variance(i) = uncertainty(i) ** 2 + noise ** 2
        residual(i) = observed(i) - data_model(i)
        if (.not.ieee_is_finite(data_model(i)) .or. .not.ieee_is_finite(variance(i))) then
            return
        endif
        if (variance(i) <= 0.d0 .or. .not.ieee_is_finite(residual(i))) then
            return
        endif
        scatter = (residual(i) / sqrt(variance(i))) ** 2
        point_loglik(i) = -0.5d0 * (scatter + log(variance(i)) + logtwopi)
        if (.not.ieee_is_finite(point_loglik(i))) then
            return
        endif
        ! Compensated sums protect high-precision comparisons over large datasets.
        corrected = point_loglik(i) - compensation(d, k)
        total = by_dataset(d, k) + corrected
        compensation(d, k) = (total - by_dataset(d, k)) - corrected
        by_dataset(d, k) = total
        corrected = scatter - chi_comp(k)
        total = chi2(k) + corrected
        chi_comp(k) = (total - chi2(k)) - corrected
        chi2(k) = total
    enddo
    component_loglik(1) = sum(by_dataset(:, 1))
    component_loglik(2) = sum(by_dataset(:, 2))
    loglik = sum(component_loglik)
    if (.not.ieee_is_finite(loglik) .or. .not.all(ieee_is_finite(chi2))) then
        return
    endif
    status = 0
end subroutine rv_transit_likelihood

! Timing-only TTV dataset likelihood. Detect foreground conjunctions even when
! the planet misses the stellar disk, matching TTVFast's event numbering.
! All integration and root finding takes place in relative time; observed and
! returned midpoints are absolute JD, preserving the legacy residual frame.
subroutine ttv_likelihood(elements, planet_mass, stellar_mass, epoch, start_time, end_time, &
        step_days, tolerance, max_steps, jacobi_mode, samples_per_orbit, max_samples, max_events, &
        dataset, planet, number, observed, uncertainty, event_count, event_model, &
        data_model, residual, point_loglik, by_dataset, loglik, status, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: nobs, npl, max_steps, jacobi_mode, samples_per_orbit, max_samples, max_events
    integer, intent(in) :: dataset(nobs), planet(nobs), number(nobs)
    real(8), intent(in) :: elements(npl, 6), planet_mass(npl), stellar_mass, epoch, start_time, end_time
    real(8), intent(in) :: step_days, tolerance, observed(nobs), uncertainty(nobs)
    integer, intent(out) :: event_count(npl), status
    real(8), intent(out) :: event_model(max_events, npl, 4), data_model(nobs), residual(nobs)
    real(8), intent(out) :: point_loglik(nobs), by_dataset(10), loglik
    real(8), parameter :: logtwopi = 1.837877066409345483560659472811d0
    ! A normalization scale only: timing must not assume a 1-Rsun star
    ! and reject valid ultra-short-period planets around small stars.
    real(8), parameter :: geometry_scale = 1.d-6
    real(8), parameter :: radius_au = geometry_scale * 6.957d8 / 1.49597892d11
    real(8), allocatable :: grid(:), geometry(:, :, :)
    real(8) :: axes(npl), cadence, scale, lo, hi, left, right, middle, h, g0, g1, g, root, clock_time
    real(8) :: r(3), v(3), compensation(10), corrected, total, span, ngrid_real
    integer :: ngrid, i, j, k, iteration, d, n, allocation_status
    status = 7
    event_count = 0
    event_model = 0.d0
    data_model = 0.d0
    residual = 0.d0
    point_loglik = 0.d0
    by_dataset = 0.d0
    loglik = -huge(1.d0)
    if (npl < 1 .or. npl > 9 .or. nobs < 1 .or. max_events < 1 .or. max_samples < 4) then
        return
    endif
    if (samples_per_orbit < 32 .or. max_steps < 1 .or. jacobi_mode < 0 .or. jacobi_mode > 1) then
        return
    endif
    if (.not.all(ieee_is_finite(elements)) .or. .not.all(ieee_is_finite(planet_mass))) then
        return
    endif
    if (.not.all(ieee_is_finite([stellar_mass, epoch, start_time, end_time, step_days, tolerance]))) then
        return
    endif
    if (stellar_mass <= 0.d0 .or. step_days <= 0.d0 .or. end_time <= start_time) then
        return
    endif
    if (tolerance < 1.d-15 .or. tolerance > 1.d-3 .or. any(planet_mass < 0.d0)) then
        return
    endif
    if (any(elements(:, 1) <= 0.d0) .or. any(elements(:, 2) < 0.d0) .or. any(elements(:, 2) >= 1.d0)) then
        return
    endif
    if (any(elements(:, 5) < 0.d0) .or. any(elements(:, 5) > 180.d0)) then
        return
    endif
    if (any(dataset < 1) .or. any(dataset > 10) .or. any(planet < 1) .or. any(planet > npl)) then
        return
    endif
    if (any(number < 1) .or. .not.all(ieee_is_finite(observed))) then
        return
    endif
    if (.not.all(ieee_is_finite(uncertainty)) .or. any(uncertainty <= 0.d0)) then
        return
    endif
    scale = minval(elements(:, 1) * (1.d0 - elements(:, 2)) ** 1.5d0 / sqrt(1.d0 + elements(:, 2)))
    cadence = scale / dble(samples_per_orbit)
    lo = start_time - epoch
    hi = end_time - epoch
    span = hi - lo
    ngrid_real = span / cadence + 5.d0
    status = 9
    if (.not.ieee_is_finite(ngrid_real)) then
        return
    endif
    if (ngrid_real > max_samples .or. ngrid_real * npl * 6.d0 > 64000000.d0) then
        return
    endif
    ngrid = ceiling(span / cadence) + 5
    allocate(grid(ngrid), geometry(ngrid, npl, 6), stat = allocation_status)
    if (allocation_status /= 0) then
        return
    endif
    ! A sample on either side permits minima exactly at either bound.
    do i = 1, ngrid
        grid(i) = lo - cadence + (span + 2.d0 * cadence) * dble(i - 1) / dble(ngrid - 1)
    enddo
    axes = 1.d0
    call rv_transit_geometry_core(grid, elements, planet_mass, axes, stellar_mass, geometry_scale, &
        1, step_days, tolerance, max_steps, jacobi_mode, geometry, status, ngrid, npl)
    if (status /= 0) then
        return
    endif
    do j = 1, npl
        do i = 1, ngrid - 1
            g0 = dot_product(geometry(i, j, 1:2), geometry(i, j, 4:5))
            g1 = dot_product(geometry(i + 1, j, 1:2), geometry(i + 1, j, 4:5))
            if (g0 > 0.d0 .or. g1 <= 0.d0) then
                cycle
            endif
            h = grid(i + 1) - grid(i)
            left = 0.d0
            right = 1.d0
            do iteration = 1, 64
                middle = 0.5d0 * (left + right)
                call interpolate(middle, r, v)
                g = dot_product(r(1:2), v(1:2))
                if (g <= 0.d0) then
                    left = middle
                else
                    right = middle
                endif
                if ((right - left) * h < 1.d-12) then
                    exit
                endif
            enddo
            root = grid(i) + 0.5d0 * (left + right) * h
            call interpolate(0.5d0 * (left + right), r, v)
            if (r(3) <= 0.d0 .or. root < lo - 1.d-10 .or. root > hi + 1.d-10) then
                cycle
            endif
            root = max(lo, min(hi, root))
            n = event_count(j) + 1
            status = 10
            if (n > max_events) then
                return
            endif
            event_count(j) = n
            clock_time = epoch + root
            event_model(n, j, :) = [dble(n), clock_time, &
                sqrt(dot_product(r(1:2), r(1:2))) * radius_au, &
                sqrt(dot_product(v(1:2), v(1:2))) * radius_au]
        enddo
    enddo
    compensation = 0.d0
    status = 8
    do k = 1, nobs
        j = planet(k)
        n = number(k)
        d = dataset(k)
        if (n > event_count(j)) then
            return
        endif
        data_model(k) = event_model(n, j, 2)
        residual(k) = observed(k) - data_model(k)
        point_loglik(k) = -0.5d0 * ((residual(k) / uncertainty(k)) ** 2 + 2.d0 * log(uncertainty(k)) + logtwopi)
        if (.not.ieee_is_finite(point_loglik(k))) then
            return
        endif
        corrected = point_loglik(k) - compensation(d)
        total = by_dataset(d) + corrected
        compensation(d) = (total - by_dataset(d)) - corrected
        by_dataset(d) = total
    enddo
    loglik = sum(by_dataset)
    if (.not.ieee_is_finite(loglik)) then
        status = 7
        return
    endif
    status = 0
contains
    subroutine interpolate(u, position, velocity)
        real(8), intent(in) :: u
        real(8), intent(out) :: position(3), velocity(3)
        real(8) :: u2, u3, p0(3), p1(3), v0(3), v1(3)
        u2 = u * u
        u3 = u2 * u
        p0 = geometry(i, j, 1:3)
        p1 = geometry(i + 1, j, 1:3)
        v0 = geometry(i, j, 4:6)
        v1 = geometry(i + 1, j, 4:6)
        position = (2 * u3 - 3 * u2 + 1) * p0 + (u3 - 2 * u2 + u) * h * v0 &
 + ( -2 * u3 + 3 * u2) * p1 + (u3 - u2) * h * v1
        velocity = ((6 * u2 - 6 * u) * p0 + ( -6 * u2 + 6 * u) * p1) / h &
 + (3 * u2 - 4 * u + 1) * v0 + (3 * u2 - 2 * u) * v1
    end subroutine interpolate
end subroutine ttv_likelihood
