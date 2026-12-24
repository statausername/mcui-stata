*! mcui_d.ado - Monte Carlo Uncertainty Intervals for Population-Based Event Measures
*! Version 3.0 - 21dec2026
*! Author: Dr. Ahmad Khosravi
*! Department of Epidemiology, Shahroud University of Medical Sciences
*! Email: epidemiologyshmu@gmail.com
*! License: MIT

program define mcui_d, rclass
    version 16

    syntax anything(id="population events") ///
        [, draws(integer 10000) ///
           cv(real 0) ///
           dist(string) ///
           eventdist(string) ///
           nbalpha(real 0) ///
           seed(integer 12345) ///
           per(real 100000) ///
           level(real 95)]

    * Parse the two positional arguments.
    tokenize `"`anything'"'
    local pop    `"`1'"'
    local events `"`2'"'
    local extra  `"`3'"'

    if `"`pop'"' == "" | `"`events'"' == "" | `"`extra'"' != "" {
        di as error "Usage: mcui_d population events [, draws() cv() dist() eventdist() nbalpha() seed() per() level()]"
        exit 198
    }

    capture confirm number `pop'
    if _rc {
        di as error "population must be numeric"
        exit 198
    }
    capture confirm number `events'
    if _rc {
        di as error "events must be numeric"
        exit 198
    }

    local pop    = real(`"`pop'"')
    local events = real(`"`events'"')

    * Validate the observed inputs.
    if missing(`pop') | `pop' <= 0 {
        di as error "population must be greater than zero"
        exit 198
    }
    if missing(`events') | `events' < 0 {
        di as error "events must be greater than or equal to zero"
        exit 198
    }
    if `events' != floor(`events') {
        di as error "events must be a nonnegative integer count"
        exit 198
    }
    if `draws' < 100 {
        di as error "draws() must be at least 100"
        exit 198
    }
    if `seed' < 0 | `seed' > 2147483647 {
        di as error "seed() must be between 0 and 2147483647"
        exit 198
    }
    if missing(`cv') | `cv' < 0 {
        di as error "cv() must be greater than or equal to zero"
        exit 198
    }
    if missing(`per') | `per' <= 0 {
        di as error "per() must be greater than zero"
        exit 198
    }
    if missing(`level') | `level' <= 0 | `level' >= 100 {
        di as error "level() must be strictly between 0 and 100"
        exit 198
    }

    * Population distribution.
    local dist = lower(strtrim("`dist'"))
    if "`dist'" == "" local dist "lognormal"
    if !inlist("`dist'", "normal", "lognormal", "gamma") {
        di as error "dist() must be normal, lognormal, or gamma"
        exit 198
    }
    if "`dist'" == "gamma" & `cv' > 0 & (`cv' < 1e-4 | `cv' > 100) {
        di as error "For dist(gamma), positive cv() must be between 1e-4 and 100 (Stata rgamma() parameter limits)"
        exit 198
    }

    * Event-count distribution.
    local eventdist = lower(strtrim("`eventdist'"))
    if "`eventdist'" == "" local eventdist "poisson"
    if !inlist("`eventdist'", "poisson", "binomial", "nb") {
        di as error "eventdist() must be poisson, binomial, or nb"
        exit 198
    }

    if "`eventdist'" == "nb" {
        if missing(`nbalpha') | `nbalpha' <= 0 {
            di as error "eventdist(nb) requires nbalpha() greater than zero"
            exit 198
        }
        * rgamma(shape,scale) supports shape from 1e-4 through 1e8.
        if `nbalpha' < 1e-8 | `nbalpha' > 10000 {
            di as error "nbalpha() must be between 1e-8 and 10000 for the NB2 gamma-mixture parameterization"
            exit 198
        }
    }
    else if `nbalpha' != 0 {
        di as error "nbalpha() can be specified only with eventdist(nb)"
        exit 198
    }

    if "`eventdist'" == "binomial" {
        if `pop' != floor(`pop') {
            di as error "eventdist(binomial) requires population to be an integer number of persons"
            exit 198
        }
        if `pop' > 1e11 {
            di as error "eventdist(binomial) requires population no greater than 1e11 (Stata rbinomial() limit)"
            exit 198
        }
        if `events' > `pop' {
            di as error "For eventdist(binomial), events cannot exceed population"
            exit 198
        }
    }

    * Parameters for the selected population distribution.
    if `cv' > 0 {
        if "`dist'" == "lognormal" {
            * Arithmetic mean = population and CV = cv.
            local pop_sigma = sqrt(ln(1 + `cv'^2))
            local pop_mu    = ln(`pop') - (`pop_sigma'^2)/2
        }
        else if "`dist'" == "gamma" {
            * Stata rgamma(shape, scale): mean = shape*scale; CV = 1/sqrt(shape).
            local gamma_shape = 1/(`cv'^2)
            local gamma_scale = `pop'*(`cv'^2)
        }
        else if "`dist'" == "normal" {
            local pop_sd = `pop'*`cv'
        }
    }

    * Preserve the caller's data, including a zero-observation dataset with variables.
    local had_data = (c(k) > 0 | c(N) > 0)
    if `had_data' {
        preserve
    }

    * Monte Carlo simulation.
    clear
    set seed `seed'
    capture set obs `draws'
    local obs_rc = _rc
    if `obs_rc' {
        if `had_data' restore
        di as error "Could not create the requested number of Monte Carlo draws. Reduce draws() or check available memory."
        exit `obs_rc'
    }

    * Simulate population uncertainty.
    if `cv' == 0 {
        generate double pop_draw = `pop'
    }
    else if "`dist'" == "lognormal" {
        generate double pop_draw = exp(rnormal(`pop_mu', `pop_sigma'))
    }
    else if "`dist'" == "gamma" {
        generate double pop_draw = rgamma(`gamma_shape', `gamma_scale')
    }
    else if "`dist'" == "normal" {
        generate double pop_draw = rnormal(`pop', `pop_sd')
        quietly count if pop_draw <= 0 | missing(pop_draw)
        local n_invalid = r(N)
        local iteration = 0
        while `n_invalid' > 0 & `iteration' < 100 {
            quietly replace pop_draw = rnormal(`pop', `pop_sd') if pop_draw <= 0 | missing(pop_draw)
            quietly count if pop_draw <= 0 | missing(pop_draw)
            local n_invalid = r(N)
            local iteration = `iteration' + 1
        }
        if `n_invalid' > 0 {
            if `had_data' restore
            di as error "Could not generate positive normal population draws. Reduce cv() or use dist(lognormal) or dist(gamma)."
            exit 498
        }
    }

    quietly count if pop_draw <= 0 | missing(pop_draw)
    if r(N) > 0 {
        if `had_data' restore
        di as error "Invalid population draws were generated. Check cv() and dist()."
        exit 498
    }

    * Binomial trials require integer population sizes. Round simulated sizes
    * to the nearest person; retain at least one person in every draw.
    if "`eventdist'" == "binomial" {
        replace pop_draw = max(1, round(pop_draw))
        quietly summarize pop_draw, meanonly
        if r(max) > 1e11 {
            if `had_data' restore
            di as error "A simulated population exceeded 1e11, the Stata rbinomial() limit. Reduce cv() or population."
            exit 498
        }
    }

    * Generate event counts conditional on the population draw.
    generate double events_draw = 0

    if "`eventdist'" == "poisson" {
        generate double event_mean = (`events'/`pop') * pop_draw
        quietly count if event_mean > 1e11
        if r(N) > 0 {
            if `had_data' restore
            di as error "A simulated Poisson mean exceeded 1e11, the Stata rpoisson() limit."
            exit 498
        }
        * Stata rpoisson() is defined for means >= 1e-6. Means below that
        * numerical floor are set to zero (their expected count is negligible).
        replace events_draw = rpoisson(event_mean) if event_mean >= 1e-6
    }
    else if "`eventdist'" == "binomial" {
        local p = `events'/`pop'
        if `p' == 0 {
            replace events_draw = 0
        }
        else if `p' == 1 {
            replace events_draw = pop_draw
        }
        else if `p' <= 1e-8 {
            * Rare-event Poisson limit to avoid the lower p boundary of rbinomial().
            generate double event_mean = pop_draw * `p'
            quietly count if event_mean > 1e11
            if r(N) > 0 {
                if `had_data' restore
                di as error "A simulated rare-event mean exceeded 1e11."
                exit 498
            }
            replace events_draw = rpoisson(event_mean) if event_mean >= 1e-6
        }
        else if (1 - `p') <= 1e-8 {
            * Simulate failures using the Poisson limit, then subtract from N.
            generate double failure_mean = pop_draw * (1 - `p')
            quietly count if failure_mean > 1e11
            if r(N) > 0 {
                if `had_data' restore
                di as error "A simulated failure mean exceeded 1e11."
                exit 498
            }
            generate double failures_draw = 0
            replace failures_draw = rpoisson(failure_mean) if failure_mean >= 1e-6
            replace events_draw = pop_draw - failures_draw
        }
        else {
            replace events_draw = rbinomial(pop_draw, `p')
        }
    }
    else if "`eventdist'" == "nb" {
        generate double event_mean = (`events'/`pop') * pop_draw
        quietly count if event_mean > 1e11
        if r(N) > 0 {
            if `had_data' restore
            di as error "A simulated NB2 mean exceeded 1e11."
            exit 498
        }
        * NB2 as a Poisson-Gamma mixture:
        * Lambda ~ Gamma(shape=1/alpha, scale=alpha*mu), Y|Lambda ~ Poisson(Lambda).
        generate double lambda_draw = 0
        replace lambda_draw = rgamma(1/`nbalpha', `nbalpha'*event_mean) if event_mean >= 1e-6
        quietly count if lambda_draw > 1e11
        if r(N) > 0 {
            if `had_data' restore
            di as error "A simulated NB2 latent Poisson mean exceeded 1e11. Reduce nbalpha() or the expected event count."
            exit 498
        }
        replace events_draw = rpoisson(lambda_draw) if lambda_draw >= 1e-6
    }

    generate double rate_draw = events_draw / pop_draw

    * Central percentile uncertainty interval.
    local lower_p = (100 - `level')/2
    local upper_p = 100 - `lower_p'
    quietly _pctile rate_draw, p(`lower_p' `upper_p')
    local ui_low  = r(r1)
    local ui_high = r(r2)
    quietly summarize rate_draw, meanonly
    local rate_mean = r(mean)

    * Restore the caller's dataset.
    if `had_data' {
        restore
    }
    else {
        clear
    }

    * Point estimate and scaled results.
    local rate_pt = `events'/`pop'

    di as text ""
    di as text "{hline 70}"
    di as text "  Monte Carlo Uncertainty Interval for a Population-Based Measure"
    di as text "{hline 70}"
    di as text "  Population:          " as result %14.0f `pop'
    di as text "  Events:              " as result %14.0f `events'
    di as text "  Event distribution:  " as result "`eventdist'"
    if "`eventdist'" == "nb" {
        di as text "  NB2 alpha:           " as result %14.6g `nbalpha'
    }
    di as text "  Population dist.:    " as result "`dist'"
    di as text "  Population CV:       " as result %14.4f `cv'
    di as text "  Monte Carlo draws:   " as result %14.0f `draws'
    di as text "{hline 70}"
    di as text "  Measure per " as result %10.0f `per' as text " population:"
    di as text "    Point estimate:    " as result %12.4f (`rate_pt'*`per')
    di as text "    Mean of draws:     " as result %12.4f (`rate_mean'*`per')
    di as text "    " as result %5.1f `level' as text "% percentile UI: [" ///
        as result %12.4f (`ui_low'*`per') as text " , " ///
        as result %12.4f (`ui_high'*`per') as text "]"
    di as text "{hline 70}"

    * Returned results.
    return scalar rate        = `rate_pt'
    return scalar rate_per    = `rate_pt'*`per'
    return scalar ui_low      = `ui_low'
    return scalar ui_high     = `ui_high'
    return scalar ui_low_per  = `ui_low'*`per'
    return scalar ui_high_per = `ui_high'*`per'
    return scalar rate_mean   = `rate_mean'
    return scalar draws       = `draws'
    return scalar cv          = `cv'
    return scalar level       = `level'
    return scalar nbalpha     = `nbalpha'
    return local  dist        "`dist'"
    return local  eventdist   "`eventdist'"
end
