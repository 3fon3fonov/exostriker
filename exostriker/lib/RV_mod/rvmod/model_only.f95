! Astrometric predictions in ExTRA's east/north convention. No observations,
! uncertainties, likelihoods or optimizer state are used by this entry point.
subroutine astrometry_model(times, orbits, standard, observer, epoch, scan_angle, &
        east, north, along_scan, parts, status, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: nobs, npl
    ! Orbits: P [day], e, omega/i/node [rad], periastron JD, stellar axis [mas].
    ! Standard: RA/Dec [deg], parallax [mas], mu_alpha_star/mu_delta [mas/yr].
    real(8), intent(in) :: times(nobs), orbits(npl, 7), standard(5), observer(nobs, 3)
    real(8), intent(in) :: epoch, scan_angle(nobs)
    real(8), intent(out) :: east(nobs), north(nobs), along_scan(nobs), parts(nobs, npl, 2)
    integer, intent(out) :: status
    real(8), parameter :: pi = 3.1415926535897932384626433832795d0
    real(8) :: ra, dec, p, ecc, w, inc, node, axis, ma, ea, lo, hi, f, trial, x, y
    real(8) :: aa, bb, ff, gg, pa, pd
    integer :: i, j, k
    status = 1
    east = 0.d0
    north = 0.d0
    along_scan = 0.d0
    parts = 0.d0
    if (nobs < 1 .or. npl < 0 .or. npl > 9) then
        return
    endif
    if (.not.all(ieee_is_finite(times)) .or. .not.all(ieee_is_finite(orbits))) then
        return
    endif
    if (.not.all(ieee_is_finite(standard)) .or. .not.all(ieee_is_finite(observer))) then
        return
    endif
    if (.not.ieee_is_finite(epoch) .or. .not.all(ieee_is_finite(scan_angle))) then
        return
    endif
    if (abs(standard(2)) >= 90.d0 .or. standard(3) < 0.d0) then
        return
    endif
    if (any(orbits(:, 1) <= 0.d0) .or. any(orbits(:, 2) < 0.d0) .or. any(orbits(:, 2) >= 1.d0)) then
        return
    endif
    if (any(orbits(:, 7) < 0.d0)) then
        return
    endif
    ra = standard(1) * pi / 180.d0
    dec = standard(2) * pi / 180.d0
    do i = 1, nobs
        ! Preserve ExTRA.standard_model(tangential=True), including its RA factor.
        pa = ( -observer(i, 1) * sin(ra) + observer(i, 2) * cos(ra)) / cos(dec)
        pd = ( -observer(i, 1) * cos(ra) - observer(i, 2) * sin(ra)) * sin(dec) + observer(i, 3) * cos(dec)
        east(i) = standard(4) * (times(i) - epoch) / 365.25d0 + standard(3) * pa
        north(i) = standard(5) * (times(i) - epoch) / 365.25d0 + standard(3) * pd
    enddo
    do j = 1, npl
        p = orbits(j, 1)
        ecc = orbits(j, 2)
        w = orbits(j, 3)
        inc = orbits(j, 4)
        node = orbits(j, 5)
        axis = orbits(j, 7)
        aa = axis * (cos(w) * cos(node) - sin(w) * sin(node) * cos(inc))
        bb = axis * (cos(w) * sin(node) + sin(w) * cos(node) * cos(inc))
        ff = axis * ( -sin(w) * cos(node) - cos(w) * sin(node) * cos(inc))
        gg = axis * ( -sin(w) * sin(node) + cos(w) * cos(node) * cos(inc))
        do i = 1, nobs
            ma = modulo(2.d0 * pi * modulo(times(i) - orbits(j, 6), p) / p + pi, 2.d0 * pi) - pi
            ea = ma
            lo = -pi
            hi = pi
            do k = 1, 100
                f = ea - ecc * sin(ea) - ma
                if (abs(f) < 2.d-15) then
                    exit
                endif
                if (f < 0.d0) then
                    lo = ea
                else
                    hi = ea
                endif
                trial = ea - f / (1.d0 - ecc * cos(ea))
                if (trial <= lo .or. trial >= hi) then
                    trial = 0.5d0 * (lo + hi)
                endif
                ea = trial
            enddo
            if (k > 100) then
                status = 2
                return
            endif
            x = cos(ea) - ecc
            y = sqrt(1.d0 - ecc ** 2) * sin(ea)
            parts(i, j, :) = [bb * x + gg * y, aa * x + ff * y]
            east(i) = east(i) + parts(i, j, 1)
            north(i) = north(i) + parts(i, j, 2)
        enddo
    enddo
    ! Gaia position angle measured from north towards east, in radians.
    along_scan = east * sin(scan_angle) + north * cos(scan_angle)
    status = 0
end subroutine astrometry_model

! Search foreground conjunctions independently of the RV/flux sampling grid.
! Empty observation arrays stay inside Fortran for f2py compatibility.
subroutine timing_model(elements, masses, stellar_mass, epoch, start_time, end_time, mode, axes, &
        step, tolerance, max_steps, jacobi_mode, samples_per_orbit, max_samples, max_events, counts, events, &
            status, npl)
    implicit none
    integer, intent(in) :: npl, mode, max_steps, jacobi_mode, samples_per_orbit, max_samples, max_events
    real(8), intent(in) :: elements(npl, 6), masses(npl), stellar_mass, epoch, start_time, end_time, axes(npl)
    real(8), intent(in) :: step, tolerance
    integer, intent(out) :: counts(npl), status
    real(8), intent(out) :: events(max_events, npl, 4)
    integer :: empty_int(0)
    real(8) :: empty_real(0), prediction(0), residual(0), point_loglik(0), by_dataset(10), loglik
    call joint_timing_likelihood(elements, masses, stellar_mass, epoch, start_time, end_time, mode, axes, &
        step, tolerance, max_steps, jacobi_mode, samples_per_orbit, max_samples, max_events, &
        empty_int, empty_int, empty_int, empty_real, empty_real, counts, events, &
        prediction, residual, point_loglik, by_dataset, loglik, status, 0, npl)
end subroutine timing_model

subroutine astrometry_nbody(times, elements, masses, axes, stellar_mass, standard, observer, epoch, &
        scan_angle, step, tolerance, max_steps, jacobi_mode, east, north, along_scan, parts, status, nobs, npl)
    implicit none
    integer, intent(in) :: nobs, npl, max_steps, jacobi_mode
    real(8), intent(in) :: times(nobs), elements(npl, 6), masses(npl), axes(npl), stellar_mass
    real(8), intent(in) :: standard(5), observer(nobs, 3), epoch, scan_angle(nobs), step, tolerance
    real(8), intent(out) :: east(nobs), north(nobs), along_scan(nobs), parts(nobs, npl, 2)
    integer, intent(out) :: status
    real(8) :: geometry(nobs, npl, 6), empty_orbits(0, 7), empty_parts(nobs, 0, 2), factor
    integer :: j
    parts = 0.d0
    call astrometry_model(times, empty_orbits, standard, observer, epoch, scan_angle, &
        east, north, along_scan, empty_parts, status, nobs, 0)
    if (status /= 0) then
        return
    endif
    ! Tiny normalization radius avoids imposing a solar-radius collision limit.
    call rv_transit_geometry_core(times - epoch, elements, masses, axes, stellar_mass, 1.d-6, &
        1, step, tolerance, max_steps, jacobi_mode, geometry, status, nobs, npl)
    if (status /= 0) then
        return
    endif
    do j = 1, npl
        ! Heliocentric positions -> barycentric stellar reflex; R_sun -> AU.
        factor = -masses(j) / (stellar_mass + sum(masses)) * 1.d-6 * 6.957d8 / 1.49597892d11 * standard(3)
        parts(:, j, 1) = geometry(:, j, 2) * factor
        parts(:, j, 2) = geometry(:, j, 1) * factor
        east = east + parts(:, j, 1)
        north = north + parts(:, j, 2)
    enddo
    along_scan = east * sin(scan_angle) + north * cos(scan_angle)
end subroutine astrometry_nbody

! Complete geometric transit diagnostics, independent of the plotting grid.
! The output time columns remain relative to epoch to retain duration precision.
subroutine transit_event_model(elements, masses, axes, radii, stellar_mass, stellar_radius, &
        epoch, start_time, end_time, mode, step, tolerance, max_steps, jacobi_mode, &
        samples_per_orbit, max_samples, max_events, law, coeff, nquad, counts, events, status, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    integer, intent(in) :: npl, mode, max_steps, jacobi_mode, samples_per_orbit, max_samples, max_events, law, nquad
    real(8), intent(in) :: elements(npl, 6), masses(npl), axes(npl), radii(npl), stellar_mass, stellar_radius
    real(8), intent(in) :: epoch, start_time, end_time, step, tolerance, coeff(4)
    integer, intent(out) :: counts(npl), status
    ! midpoint, contacts 1..4, T14, T23, impact, sky speed, depth, mid-depth, depth time.
    real(8), intent(out) :: events(max_events, npl, 12)
    real(8), allocatable :: grid(:), geometry(:, :, :)
    real(8) :: cadence, padding, lo, hi, span, required, h, left, right, middle, g0, g1, g, root
    real(8) :: r(3), v(3), contact_times(4), impact, nan, minimum, peak, probe, value, aa, bb, c, d, fc, fd
    real(8) :: norm, mid_flux
    integer :: ngrid, i, j, k, n, iteration, allocation_status
    counts = 0
    events = 0.d0
    status = 1
    if (npl < 1 .or. npl > 9 .or. max_events < 1 .or. max_samples < 4 .or. samples_per_orbit < 32) then
        return
    endif
    if (.not.all(ieee_is_finite(elements)) .or. .not.all(ieee_is_finite(radii))) then
        return
    endif
    if (.not.all(ieee_is_finite([epoch, start_time, end_time, stellar_radius]))) then
        return
    endif
    if (end_time <= start_time .or. stellar_radius <= 0.d0 .or. any(radii < 0.d0)) then
        return
    endif
    if (any(elements(:, 1) <= 0.d0) .or. any(elements(:, 2) < 0.d0) .or. any(elements(:, 2) >= 1.d0)) then
        return
    endif
    if (nquad < 16 .or. nquad > 1024) then
        return
    endif
    call rv_transit_profile(law, coeff, norm, status)
    if (status /= 0) then
        return
    endif
    cadence = minval(elements(:, 1) * (1.d0 - elements(:, 2)) ** 1.5d0 / sqrt(1.d0 + elements(:, 2))) &
 / dble(samples_per_orbit)
    padding = maxval(elements(:, 1)) / 2.d0
    lo = start_time - epoch
    hi = end_time - epoch
    span = hi - lo + 2.d0 * padding
    required = span / cadence + 2.d0
    status = 9
    if (.not.ieee_is_finite(required) .or. required > max_samples .or. required * npl * 6.d0 > 64000000.d0) then
        return
    endif
    ngrid = ceiling(span / cadence) + 1
    allocate(grid(ngrid), geometry(ngrid, npl, 6), stat = allocation_status)
    if (allocation_status /= 0) then
        return
    endif
    do i = 1, ngrid
        grid(i) = lo - padding + span * dble(i - 1) / dble(ngrid - 1)
    enddo
    call rv_transit_geometry_core(grid, elements, masses, axes, stellar_mass, stellar_radius, &
        mode, step, tolerance, max_steps, jacobi_mode, geometry, status, ngrid, npl)
    if (status /= 0) then
        return
    endif
    nan = ieee_value(0.d0, ieee_quiet_nan)
    do j = 1, npl
        if (radii(j) == 0.d0) then
            cycle
        endif
        do i = 1, ngrid - 1
            g0 = dot_product(geometry(i, j, 1:2), geometry(i, j, 4:5))
            g1 = dot_product(geometry(i + 1, j, 1:2), geometry(i + 1, j, 4:5))
            if (g0 > 0.d0 .or. g1 <= 0.d0) then
                cycle
            endif
            h = grid(i + 1) - grid(i)
            left = grid(i)
            right = grid(i + 1)
            do iteration = 1, 64
                middle = 0.5d0 * (left + right)
                call interpolate(middle, r, v)
                g = dot_product(r(1:2), v(1:2))
                if (g <= 0.d0) then
                    left = middle
                else
                    right = middle
                endif
                if (right - left < 1.d-12) then
                    exit
                endif
            enddo
            root = 0.5d0 * (left + right)
            call interpolate(root, r, v)
            impact = sqrt(dot_product(r(1:2), r(1:2)))
            if (root < lo - 1.d-10 .or. root > hi + 1.d-10 .or. r(3) <= 0.d0 .or. impact >= 1.d0 + radii(j)) then
                cycle
            endif
            n = counts(j) + 1
            status = 10
            if (n > max_events) then
                return
            endif
            call contact(1.d0 + radii(j), -1, contact_times(1))
            if (status /= 0) then
                return
            endif
            call contact(1.d0 + radii(j), 1, contact_times(4))
            if (status /= 0) then
                return
            endif
            contact_times(2:3) = nan
            if (impact < abs(1.d0 - radii(j))) then
                call contact(abs(1.d0 - radii(j)), -1, contact_times(2))
                if (status /= 0) then
                    return
                endif
                call contact(abs(1.d0 - radii(j)), 1, contact_times(3))
                if (status /= 0) then
                    return
                endif
            endif
            mid_flux = flux_at(root)
            minimum = mid_flux
            peak = root
            ! Search the full event, including limb-brightened profiles.
            k = 0
            do iteration = 0, 64
                probe = contact_times(1) + (contact_times(4) - contact_times(1)) * dble(iteration) / 64.d0
                value = flux_at(probe)
                if (value < minimum) then
                    minimum = value
                    peak = probe
                    k = iteration
                endif
            enddo
            aa = contact_times(1) + (contact_times(4) - contact_times(1)) * dble(max(0, k - 1)) / 64.d0
            bb = contact_times(1) + (contact_times(4) - contact_times(1)) * dble(min(64, k + 1)) / 64.d0
            c = bb - (bb - aa) * 0.6180339887498949d0
            d = aa + (bb - aa) * 0.6180339887498949d0
            fc = flux_at(c)
            fd = flux_at(d)
            do iteration = 1, 64
                if (bb - aa < 1.d-12) then
                    exit
                endif
                if (fc < fd) then
                    bb = d
                    d = c
                    fd = fc
                    c = bb - (bb - aa) * 0.6180339887498949d0
                    fc = flux_at(c)
                else
                    aa = c
                    c = d
                    fc = fd
                    d = aa + (bb - aa) * 0.6180339887498949d0
                    fd = flux_at(d)
                endif
            enddo
            if (fc < minimum) then
                minimum = fc
                peak = c
            endif
            if (fd < minimum) then
                minimum = fd
                peak = d
            endif
            if (status /= 0) then
                return
            endif
            call interpolate(root, r, v)
            counts(j) = n
            events(n, j, :) = [root, contact_times, contact_times(4) - contact_times(1), &
                contact_times(3) - contact_times(2), impact, sqrt(dot_product(v(1:2), v(1:2))), &
                1.d0 - minimum, 1.d0 - mid_flux, peak]
        enddo
    enddo
    status = 0
contains
    subroutine interpolate(t, position, velocity)
        real(8), intent(in) :: t
        real(8), intent(out) :: position(3), velocity(3)
        real(8) :: u, u2, u3, dt, p0(3), p1(3), v0(3), v1(3)
        integer :: index
        index = max(1, min(ngrid - 1, int((t - grid(1)) / (grid(ngrid) - grid(1)) * dble(ngrid - 1)) + 1))
        dt = grid(index + 1) - grid(index)
        u = (t - grid(index)) / dt
        u2 = u * u
        u3 = u2 * u
        p0 = geometry(index, j, 1:3)
        p1 = geometry(index + 1, j, 1:3)
        v0 = geometry(index, j, 4:6)
        v1 = geometry(index + 1, j, 4:6)
        position = (2 * u3 - 3 * u2 + 1) * p0 + (u3 - 2 * u2 + u) * dt * v0 + ( -2 * u3 + 3 * u2) * p1 + (u3 - u2) * dt * v1
        velocity = ((6 * u2 - 6 * u) * p0 + ( -6 * u2 + 6 * u) * p1) / dt + (3 * u2 - 4 * u + 1) * v0 + (3 * u2 - 2 * u) * v1
    end subroutine interpolate

    subroutine contact(limit, direction, tcontact)
        real(8), intent(in) :: limit
        integer, intent(in) :: direction
        real(8), intent(out) :: tcontact
        real(8) :: a, b, mid, position(3), velocity(3), edge
        integer :: index, iter
        status = 11
        tcontact = nan
        index = i
        if (direction > 0) then
            index = i + 1
        endif
        do while (index >= 1 .and. index <= ngrid)
            edge = grid(index)
            if ((edge - root) * direction > 0.d0) then
                if (sqrt(sum(geometry(index, j, 1:2) ** 2)) >= limit) then
                    a = min(root, edge)
                    b = max(root, edge)
                    do iter = 1, 64
                        mid = 0.5d0 * (a + b)
                        call interpolate(mid, position, velocity)
                        if ((sqrt(sum(position(1:2) ** 2)) - limit) * direction > 0.d0) then
                            b = mid
                        else
                            a = mid
                        endif
                        if (b - a < 1.d-12) then
                            exit
                        endif
                    enddo
                    tcontact = 0.5d0 * (a + b)
                    status = 0
                    return
                endif
            endif
            index = index + direction
        enddo
    end subroutine contact

    function flux_at(t) result(value)
        real(8), intent(in) :: t
        real(8) :: value, position(3), velocity(3), distance(1), flux(1)
        integer :: flux_status
        call interpolate(t, position, velocity)
        distance(1) = sqrt(sum(position(1:2) ** 2))
        call rv_transit_event_flux(distance, radii(j), law, coeff, nquad, flux, flux_status, 1)
        if (flux_status /= 0) then
            status = flux_status
        endif
        value = flux(1)
    end function flux_at
end subroutine transit_event_model

! Companion-minus-primary sky positions using the existing RV/transit
! companion geometry and its angular convention.
subroutine relative_astrometry_model(times, elements, planet_mass, axes, stellar_mass, stellar_radius, &
        parallax, mode, step_days, tolerance, max_steps, jacobi_mode, east, north, status, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: nobs, npl, mode, max_steps, jacobi_mode
    real(8), intent(in) :: times(nobs), elements(npl, 6), planet_mass(npl), axes(npl)
    real(8), intent(in) :: stellar_mass, stellar_radius, parallax, step_days, tolerance
    real(8), intent(out) :: east(nobs, npl), north(nobs, npl)
    integer, intent(out) :: status
    real(8) :: geometry(nobs, npl, 6), ordered_times(nobs), factor, gm(10), state(10, 6), relative(10, 6)
    integer :: order(nobs), i, j, k, selected
    east = 0.d0
    north = 0.d0
    status = 1
    if (.not.ieee_is_finite(parallax) .or. parallax <= 0.d0) then
        return
    endif
    order = [(i, i = 1, nobs)]
    do i = 2, nobs
        selected = order(i)
        j = i - 1
        do while (j >= 1)
            if (times(order(j)) <= times(selected)) then
                exit
            endif
            order(j + 1) = order(j)
            j = j - 1
        enddo
        order(j + 1) = selected
    enddo
    ordered_times = times(order)
    ! rv_transit_geometry_core already propagates companion-relative geometry
    ! from the shared RV elements. Adding 180 degrees here reverses that
    ! companion orbit a second time (HD 4747: north becomes +600, not -600 mas).
    ! Keep the stored omega, node and phase unchanged at this backend boundary.
    ! axes are already relative/Jacobi axes from the full two-body mass equation,
    ! not the smaller stellar barycentric reflex axes. Do not rescale them twice.
    call rv_transit_geometry_core(ordered_times, elements, planet_mass, axes, stellar_mass, stellar_radius, &
        mode, step_days, tolerance, max_steps, jacobi_mode, geometry, status, nobs, npl)
    if (status /= 0) then
        return
    endif
    factor = stellar_radius * 6.957d8 / 1.49597892d11 * parallax
    gm = 0.d0
    gm(1) = stellar_mass
    gm(2:npl + 1) = planet_mass
    do i = 1, nobs
        state = 0.d0
        state(2:npl + 1, :) = geometry(i, :, :)
        relative = state
        if (mode == 0) then
            ! Keplerian elements are nested Jacobi orbits; imaging is astrocentric.
            call coord_j2h(npl + 1, gm, state(:, 1), state(:, 2), state(:, 3), &
                state(:, 4), state(:, 5), state(:, 6), relative(:, 1), relative(:, 2), relative(:, 3), &
                relative(:, 4), relative(:, 5), relative(:, 6))
        endif
        do k = 1, npl
            ! Geometry x is north and y is east, as in the Thiele-Innes model.
            east(order(i), k) = relative(k + 1, 2) * factor
            north(order(i), k) = relative(k + 1, 1) * factor
        enddo
    enddo
end subroutine relative_astrometry_model

! Full mission AL predictions. Catalogue epochs and observation epochs are
! separate inputs; no reconstructed mission dates are used inside this model.
subroutine absolute_astrometry_model(times, elements, masses, axes, amplitudes, stellar_mass, stellar_radius, &
        epoch, correction, catalogue, mode, jacobi_mode, step, tolerance, max_steps, &
        east, north, orbit_east, orbit_north, along_scan, status, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: nobs, npl, mode, jacobi_mode, max_steps
    ! Catalogue columns: scan derivatives (1:5), local SSS (6:10),
    ! comparison point in degrees (11:12), SSS epoch JD (13), perspective
    ! mode (14), frame/residual flag (15), HIP point (16:17), saved sky
    ! convention (18), orbital reference parallax (19), planet mask (20:28).
    real(8), intent(in) :: times(nobs), elements(npl, 6), masses(npl), axes(npl), amplitudes(npl)
    real(8), intent(in) :: stellar_mass, stellar_radius, epoch, correction(6), catalogue(nobs, 28), step, tolerance
    real(8), intent(out) :: east(nobs), north(nobs), orbit_east(nobs), orbit_north(nobs), along_scan(nobs)
    integer, intent(out) :: status
    real(8), parameter :: pi = 3.1415926535897932384626433832795d0, masrad = pi / (180.d0 * 3600000.d0)
    real(8) :: mixed_rv(nobs, npl)
    real(8) :: query(nobs), xi(nobs), eta(nobs), plx(nobs), ge(nobs, npl), gn(nobs, npl)
    real(8) :: orbits(npl, 7), zero_observer(nobs, 3), zero_scan(nobs), zero_standard(5)
    real(8) :: dummy_e(nobs), dummy_n(nobs), dummy_al(nobs), parts(nobs, npl, 2)
    real(8) :: t, ft, pmra, pmdec, pmr, musqr, tau, z, norm, denom, parallax
    real(8) :: p(3), q(3), r(3), ph(3), qh(3), rh(3), u(3), rotated(3), eps(3), factor
    integer :: i, j
    east = 0.d0
    north = 0.d0
    orbit_east = 0.d0
    orbit_north = 0.d0
    along_scan = 0.d0
    status = 1
    if (.not.all(ieee_is_finite(catalogue)) .or. .not.all(ieee_is_finite(correction))) then
        return
    endif
    if (nobs < 1 .or. npl < 0 .or. npl > 9 .or. mode < 0 .or. mode > 2 + 2 ** npl - 1) then
        return
    endif
    query = times
    xi = 0.d0
    eta = 0.d0
    plx = 0.d0
    do i = 1, nobs
        parallax = catalogue(i, 8) + correction(3)
        if (parallax <= 0.d0 .or. catalogue(i, 19) + correction(3) <= 0.d0) then
            return
        endif
        if (catalogue(i, 14) == 0.d0) then
            xi(i) = catalogue(i, 6) + correction(1)
            eta(i) = catalogue(i, 7) + correction(2)
            plx(i) = parallax
            cycle
        endif

        ! Propagate the single-star solution from its own catalogue epoch.
        ! Proper motions are converted from mas/year to radians/year; radial
        ! motion supplies the perspective term. ft includes the light-time term.
        t = (times(i) - catalogue(i, 13)) / 365.25d0
        pmra = (catalogue(i, 9) + correction(4)) * masrad
        pmdec = (catalogue(i, 10) + correction(5)) * masrad
        pmr = correction(6) * parallax / 4.740470463533349d0 * masrad
        musqr = pmra ** 2 + pmdec ** 2
        tau = 499.004784d0 * 206264.80621425d0 * 1000.d0 / parallax / (365.25d0 * 86400.d0)
        z = sqrt(1.d0 + (musqr + pmr ** 2) * t ** 2 + 2.d0 * t * (tau * musqr + pmr))
        ft = (t + 2.d0 * tau) / (t + tau * (1.d0 + z - pmr * t))
        call triad(catalogue(i, 11), catalogue(i, 12), p, q, r)
        u = r * (1.d0 + pmr * t * ft) + (pmra * p + pmdec * q) * t * ft
        norm = sqrt(sum(u * u))
        denom = dot_product(r, u)
        if (norm <= 0.d0 .or. denom <= 0.d0) then
            return
        endif
        xi(i) = catalogue(i, 6) + correction(1) + dot_product(p, u) / denom / masrad
        eta(i) = catalogue(i, 7) + correction(2) + dot_product(q, u) / denom / masrad
        plx(i) = parallax / norm
        query(i) = catalogue(i, 13) + ft * t * 365.25d0
    enddo
    if (npl > 0) then
        if (mode == 0) then
            ! Match the 0.99.01 K-to-angular-axis constant deliberately.
            do j = 1, npl
                orbits(j, 1) = elements(j, 1)
                orbits(j, 2) = elements(j, 2)
                orbits(j, 3:5) = elements(j, [3, 5, 6]) * pi / 180.d0
                orbits(j, 6) = epoch - elements(j, 4) * elements(j, 1) / 360.d0
                orbits(j, 7) = amplitudes(j) * elements(j, 1) * 86400.d0 * sqrt(1.d0 - elements(j, 2) ** 2) &
 / (2.d0 * pi * sin(elements(j, 5) * pi / 180.d0) * 1.496d11)
            enddo
            zero_observer = 0.d0
            zero_scan = 0.d0
            zero_standard = 0.d0
            call astrometry_model(query, orbits, zero_standard, zero_observer, epoch, zero_scan, &
                dummy_e, dummy_n, dummy_al, parts, status, nobs, npl)
            if (status /= 0) then
                return
            endif
            do j = 1, npl
                do i = 1, nobs
                    factor = (catalogue(i, 19) + correction(3)) * catalogue(i, 18) * catalogue(i, 19 + j)
                    orbit_east(i) = orbit_east(i) + parts(i, j, 1) * factor
                    orbit_north(i) = orbit_north(i) + parts(i, j, 2) * factor
                enddo
            enddo
        else if (mode >= 2) then
            call mixed_orbit_model(query - epoch, elements, amplitudes, stellar_mass, mode, &
                step, tolerance, max_steps, jacobi_mode, mixed_rv, ge, gn, status, nobs, npl)
            if (status /= 0) return
            do j = 1, npl
                do i = 1, nobs
                    factor = (catalogue(i, 19) + correction(3)) * catalogue(i, 18) * catalogue(i, 19 + j)
                    orbit_east(i) = orbit_east(i) + ge(i, j) * factor
                    orbit_north(i) = orbit_north(i) + gn(i, j) * factor
                enddo
            enddo
        else
            ! Heliocentric companion positions are converted to stellar
            ! barycentric reflex with ALL masses in the denominator.
            call relative_astrometry_model(query - epoch, elements, masses, axes, stellar_mass, stellar_radius, &
                1.d0, 1, step, tolerance, max_steps, jacobi_mode, ge, gn, status, nobs, npl)
            if (status /= 0) then
                return
            endif
            ! -1 selects primary reflex in the relative convention; +1
            ! preserves the opposite historical ExTRA sky projection.
            do j = 1, npl
                do i = 1, nobs
                    factor = masses(j) / (stellar_mass + sum(masses)) * (catalogue(i, 19) + correction(3)) &
 * catalogue(i, 18) * catalogue(i, 19 + j)
                    orbit_east(i) = orbit_east(i) + ge(i, j) * factor
                    orbit_north(i) = orbit_north(i) + gn(i, j) * factor
                enddo
            enddo
        endif
    endif

    ! Add stellar reflex motion to the single-star solution, then project onto
    ! each measurement's stored scan derivatives. Preserve their original scale.
    do i = 1, nobs
        east(i) = xi(i) + orbit_east(i)
        north(i) = eta(i) + orbit_north(i)
        if (catalogue(i, 14) == 0.d0) then
            along_scan(i) = catalogue(i, 1) * east(i) + catalogue(i, 2) * north(i) + catalogue(i, 3) * plx(i) &
 + catalogue(i, 4) * (catalogue(i, 9) + correction(4)) &
 + catalogue(i, 5) * (catalogue(i, 10) + correction(5))
            if (catalogue(i, 15) == -1.d0) along_scan(i) = along_scan(i) &
 - catalogue(i, 1) * catalogue(i, 6) - catalogue(i, 2) * catalogue(i, 7) &
 - catalogue(i, 3) * catalogue(i, 8) - catalogue(i, 4) * catalogue(i, 9) - catalogue(i, 5) * catalogue(i, 10)
        else
            if (catalogue(i, 15) /= 0.d0) then
                call triad(catalogue(i, 11), catalogue(i, 12), p, q, r)
                call triad(catalogue(i, 16), catalogue(i, 17), ph, qh, rh)
                u = r + p * east(i) * masrad + q * north(i) * masrad

                ! The frame orientation and spin use the Hipparcos reference
                ! epoch here, independently of the fitted orbital epoch.
                t = (times(i) - 2448349.0625d0) / 365.25d0
                eps = ([ -0.401d0, -1.138d0, 0.335d0] + [ -0.072d0, 0.215d0, 0.077d0] * t) * masrad
                rotated = u + [eps(2) * u(3) - eps(3) * u(2), eps(3) * u(1) - eps(1) * u(3), &
                    eps(1) * u(2) - eps(2) * u(1)]
                denom = dot_product(rh, rotated)
                east(i) = dot_product(ph, rotated) / denom / masrad
                north(i) = dot_product(qh, rotated) / denom / masrad
            endif
            along_scan(i) = catalogue(i, 1) * east(i) + catalogue(i, 2) * north(i) + catalogue(i, 3) * plx(i)
        endif
    enddo
    if (.not.all(ieee_is_finite(along_scan))) then
        return
    endif
    status = 0
contains

    ! Local orthonormal basis: p points east, q north, and r towards the source.
    subroutine triad(ra, dec, p, q, r)
        real(8), intent(in) :: ra, dec
        real(8), intent(out) :: p(3), q(3), r(3)
        real(8) :: a, d
        a = ra * pi / 180.d0
        d = dec * pi / 180.d0
        p = [ -sin(a), cos(a), 0.d0]
        q = [ -sin(d) * cos(a), -sin(d) * sin(a), cos(d)]
        r = [cos(d) * cos(a), cos(d) * sin(a), sin(d)]
    end subroutine triad
end subroutine absolute_astrometry_model

! Mixed RV/absolute-astrometry orbit components. Selected planets form an
! independent period-ordered Jacobi N-body subsystem; other terms are analytic
! Keplerians about the star, exactly as in the established mixed RV convention.
! Returned sky components are stellar reflex axes in AU, with the historical
! positive companion projection; the caller applies its sky/node convention.
subroutine mixed_orbit_model(times, elements, amplitudes, stellar_mass, mode, step_days, tolerance, &
        max_steps, jacobi_mode, rv_parts, east, north, status, nobs, npl)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer, intent(in) :: nobs, npl, mode, max_steps, jacobi_mode
    real(8), intent(in) :: times(nobs), elements(npl, 6), amplitudes(npl), stellar_mass, step_days, tolerance
    real(8), intent(out) :: rv_parts(nobs, npl), east(nobs, npl), north(nobs, npl)
    integer, intent(out) :: status
    real(8), parameter :: pi = 3.1415926535897932384626433832795d0, day = 86400.d0
    real(8), parameter :: gsun = 1.32712440018d20, au = 1.49597892d11, radius = 1.d-6
    real(8) :: selected_elements(npl, 6), masses(npl), axes(npl), geometry(nobs, npl, 6)
    real(8) :: ordered_times(nobs), inner, kbar, coeff, lo, hi, mid, factor, total
    real(8) :: ecc, omega, inc, node, ma, ea, f, trial, den, sq, axis, x, y, aa, bb, ff, gg
    integer :: selected(npl), order(nobs), i, j, k, nd, index, iteration
    status = 1
    rv_parts = 0.d0
    east = 0.d0
    north = 0.d0
    if (npl < 1 .or. npl > 9 .or. nobs < 1 .or. mode < 2 .or. mode > 2 + 2 ** npl - 1) return
    if (.not.all(ieee_is_finite(elements)) .or. .not.all(ieee_is_finite(amplitudes))) return
    if (.not.all(ieee_is_finite(times)) .or. .not.ieee_is_finite(stellar_mass)) return
    if (stellar_mass <= 0.d0 .or. any(amplitudes < 0.d0)) return
    if (any(elements(:, 1) <= 0.d0) .or. any(elements(:, 2) < 0.d0) .or. any(elements(:, 2) >= 1.d0)) return
    if (any(elements(:, 5) <= 0.d0) .or. any(elements(:, 5) >= 180.d0)) return
    nd = 0
    inner = stellar_mass
    do j = 1, npl
        if (.not.btest(mode - 2, j - 1)) cycle
        nd = nd + 1
        selected(nd) = j
        selected_elements(nd, :) = elements(j, :)
        kbar = amplitudes(j) * sqrt(1.d0 - elements(j, 2) ** 2) / abs(sin(elements(j, 5) * pi / 180.d0))
        coeff = (2.d0 * pi * gsun / (elements(j, 1) * day)) ** (1.d0 / 3.d0)
        lo = 0.d0
        hi = max(2.d0 * kbar * inner ** (2.d0 / 3.d0) / coeff, 1.d-12)
        do iteration = 1, 100
            if (coeff * hi / (inner + hi) ** (2.d0 / 3.d0) >= kbar) exit
            hi = hi * 2.d0
        enddo
        do iteration = 1, 80
            mid = (lo + hi) * 0.5d0
            if (coeff * mid / (inner + mid) ** (2.d0 / 3.d0) > kbar) then
                hi = mid
            else
                lo = mid
            endif
        enddo
        masses(nd) = (lo + hi) * 0.5d0
        if (kbar == 0.d0) masses(nd) = 0.d0
        inner = inner + masses(nd)
        axes(nd) = 1.d0
    enddo
    ! Stable observation sorting also supports perspective-corrected epochs.
    order = [(i, i = 1, nobs)]
    do i = 2, nobs
        index = order(i)
        j = i - 1
        do while (j >= 1)
            if (times(order(j)) <= times(index)) exit
            order(j + 1) = order(j)
            j = j - 1
        enddo
        order(j + 1) = index
    enddo
    ordered_times = times(order)
    if (nd > 0) then
        call rv_transit_geometry_core(ordered_times, selected_elements(1:nd, :), masses(1:nd), axes(1:nd), &
            stellar_mass, radius, 1, step_days, tolerance, max_steps, jacobi_mode, &
            geometry(:, 1:nd, :), status, nobs, nd)
        if (status /= 0) return
        total = stellar_mass + sum(masses(1:nd))
        do k = 1, nd
            j = selected(k)
            factor = masses(k) / total * radius * 6.957d8
            rv_parts(order, j) = geometry(:, k, 6) * factor / day
            east(order, j) = geometry(:, k, 2) * factor / au
            north(order, j) = geometry(:, k, 1) * factor / au
        enddo
    endif
    do j = 1, npl
        if (btest(mode - 2, j - 1)) cycle
        ecc = elements(j, 2)
        omega = elements(j, 3) * pi / 180.d0
        inc = elements(j, 5) * pi / 180.d0
        node = elements(j, 6) * pi / 180.d0
        sq = sqrt(1.d0 - ecc ** 2)
        ! Match the established absolute-astrometry K-to-angular-axis constant.
        axis = amplitudes(j) * elements(j, 1) * day * sq / (2.d0 * pi * sin(inc) * 1.496d11)
        aa = axis * (cos(omega) * cos(node) - sin(omega) * sin(node) * cos(inc))
        bb = axis * (cos(omega) * sin(node) + sin(omega) * cos(node) * cos(inc))
        ff = axis * (-sin(omega) * cos(node) - cos(omega) * sin(node) * cos(inc))
        gg = axis * (-sin(omega) * sin(node) + cos(omega) * cos(node) * cos(inc))
        do i = 1, nobs
            ma = modulo(elements(j, 4) * pi / 180.d0 + 2.d0 * pi * times(i) / elements(j, 1) + pi, &
                2.d0 * pi) - pi
            ea = ma
            lo = -pi
            hi = pi
            do iteration = 1, 100
                f = ea - ecc * sin(ea) - ma
                if (abs(f) < 2.d-15) exit
                if (f < 0.d0) then
                    lo = ea
                else
                    hi = ea
                endif
                trial = ea - f / (1.d0 - ecc * cos(ea))
                if (trial <= lo .or. trial >= hi) trial = 0.5d0 * (lo + hi)
                ea = trial
            enddo
            if (iteration > 100) then
                status = 2
                return
            endif
            den = 1.d0 - ecc * cos(ea)
            rv_parts(i, j) = amplitudes(j) * (cos(omega) * (cos(ea) - ecc) / den &
                - sin(omega) * sq * sin(ea) / den + ecc * cos(omega))
            x = cos(ea) - ecc
            y = sq * sin(ea)
            east(i, j) = bb * x + gg * y
            north(i, j) = aa * x + ff * y
        enddo
    enddo
    status = 0
end subroutine mixed_orbit_model
