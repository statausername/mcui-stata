# Monte Carlo Uncertainty Interval Estimation for Population-Based Event Measures

## Overview

`mcui_d` is a Stata command that calculates point estimates and model-based Monte Carlo percentile uncertainty intervals (UIs) for population-based event measures.

The command supports different event-count distributions:

- Poisson
- Binomial
- Negative binomial (NB2)

Population uncertainty can optionally be incorporated using:

- Normal distribution
- Lognormal distribution
- Gamma distribution

## Description

The point estimate is calculated as the number of events divided by the population.

The denominator is a population count, not person-time. Therefore, this command is intended for population-based proportions, risks, or event counts per population over a defined period. It does not calculate incidence or mortality rates based on person-years.

For cumulative incidence/risk, the denominator should represent the population at risk at the beginning of the period. The numerator and denominator must refer to the same target population and observation period.

When population uncertainty is included, the expected number of events changes in proportion to each simulated population draw. Event counts are generated conditional on the simulated population.

## Output

The command reports:

- Point estimate
- Mean of simulated measures
- Lower limit of the central percentile uncertainty interval
- Upper limit of the central percentile uncertainty interval

Results are expressed per the scale specified by `per()` (100,000 by default).

## Installation

See the installation instructions and package files included in this repository.

## Example

Reproducible examples are provided in the `examples` folder.

## Tests

Test files are provided in the `tests` folder.

## Requirements

The required Stata version and any dependencies are described in the package documentation.

## Author

Ahmad Khosravi

## License

See the `LICENSE` file for licensing terms.
