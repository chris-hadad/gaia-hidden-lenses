# Two positions and two fitted motions

[Two missions](TWO-MISSIONS.md) · [The perpendicular component](ONE-COMPONENT.md) · [Sources](SOURCES.md)

The reference epoch is the time at which a fitted position is quoted. It need not be the middle of the scan times. A position and a slope from the same fit usually have correlated errors. Even an error-free fit to a curved path can differ from its position and velocity at the reference epoch.

## What the documents support

[ESA's mission summary, page xv](https://www.cosmos.esa.int/documents/532822/552851/vol1_all.pdf#page=15) gives a Hipparcos measurement interval of 1989.85–1993.21 and a reference epoch of 1991.25. For bright stars with Hp below 9, median uncertainties on the two position coordinates are 0.77 and 0.64 milliarcseconds (mas) and on proper motion 0.88 and 0.74 mas/year. These are per star.

[Gaia EDR3](https://arxiv.org/abs/2012.03380) uses 2016.0, with median proper motion uncertainties around 0.02–0.03 mas/year at G from 9 to 14. [Hernández et al., §2.2](https://arxiv.org/html/2612.03167) give 1,009 days for the DR3 astrometry. [Kervella et al., §2.4](https://arxiv.org/pdf/2109.10912#page=3) use 1,038 days when discussing EDR3 smearing. Our shorter synthetic span uses 1,009.

[The DR4 solution](https://arxiv.org/html/2612.03167) uses 2017.5. Of 2,005.5 days in the release, the first 77.7 were excluded from the astrometric solution. The astrometric observations span **1,927.8 days**, with interruptions. The median formal motion uncertainty at those magnitudes is about 0.005 mas/year. Section 7.4 discusses underestimation. Fitting, outlier rejection and inferred excess noise affect the result.

## What we assigned

Our [scan models](checks/baseline/response.py) are artificial. Use 36 old scans (H), 34 in the shorter recent window (E) or 64 in the longer one (G). The recent windows share 32 labels. Use one of them at a time. For scan orientation a, epoch offset u and annual phase f the row for a linearized fit is

```math
 \ell=(\cos a,\sin a),\qquad
 X_i=(\ell,u\ell,\ell\cdot(\cos f,0.6\sin f)).
```

Here f is 2π times the elapsed years since 2000. G adds a colour column 0.32 times the sum of sin(2a) and 0.3 cos(2f+a), with a Gaussian prior SD of .085 inverse micrometres. The fitted response to the scan readings is

```math
 (X^\mathsf{T} W X+\Lambda)^{-1}X^\mathsf{T} W .
```

The diagonal weights use a per-star SD of 3.05, .085 and .047 mas for H, E and G respectively, times 1 + 0.18 cos(2a+f). Only the colour coefficient has a penalty in the matrix Λ. Keep the two positions and two motions at each epoch. A static parallax in these columns is fitted out. Changing parallax, a nonlinear sky frame and imperfect common-motion removal need separate calibration.

The scan errors, colour deviations, added old-slope noise, differential trend and extra registration error in the [one-star version](ONE-STAR.md) are jointly centered Gaussian and independent of the orbits. Their independent coordinates and scans share only the terms specified below. Draw them afresh for each system.

For simulated errors inflate the per-star scan SDs by 1.10, 1.37 and 1.20 respectively. Correlation .12 between the two stars makes the differential scan SD √1.76 times a single one. Shared recent scans have correlation .60 across releases. Draw independent true colour deviations from the stated prior. Add .20 mas/year of independent error per H slope per star, and a common differential trend per pair with SD .006 mas/year, zero at 2017.5. Use independent systems. These joint values are **assumptions**. [Brandt](https://arxiv.org/abs/2105.11662) describes actual cross-calibration for EDR3. It does not calibrate our model.

| Relative measurement error, m/s per coordinate | Longer | Shorter |
|---|---:|---:|
| Old slope | 810, 794 | 810, 794 |
| Recent slope | 7.8, 7.3 | 31.0, 37.4 |
| Long velocity from the two positions | 31.3, 28.5 | 33.2, 30.2 |
| Mean of the two local slopes | 405, 397 | 405, 398 |
| Recent minus long velocity | 31.7, 28.8 | 45.0, 47.7 |

Two versions of the long velocity reuse the old position. The SD of their difference is about 2.13 and 1.99 m/s in this model. Falsely treating them as independent gives 45.65 and 41.47 m/s. Using two catalogues can make a *difference* much better measured than either slope, without creating a new independent sample.

In each coordinate the adjustment to the epoch minimizing position variance is minus the position-motion covariance divided by motion variance. After moving both positions to those times, divide by the new elapsed interval. Our nominal 26.25-year span becomes 25.7105 and 26.2054 years in the two coordinates. Moving the positions while keeping the original divisor gives errors of −6.37 and +0.27 m/s even for a straight motion of (+310, −160) m/s.

## A covariance matrix cannot specify the time response

Keep every scan direction and date. Give scan i two possible weights, its assigned value times 1 plus or minus a number δᵢ. Choose δ perpendicular to **every** vector of weighted products of columns of X. Both weight systems then give exactly the same normal matrix and formal covariance. Even after the noise inflations, the fitted covariance within that mission still agrees. The scan part depends on the normal matrix and penalty only. The colour leakage is a column of the identity minus the inverse normal matrix times the penalty. Other error terms do not change. We make no such assertion about cross-covariance with a separately reweighted release.

For a 40-year circular hidden orbit seen face on, J = .50 km/s, choose phase zero at 2017.5. Project the contributions to the first motion coordinate onto that perpendicular space and rescale the largest absolute entry to .85. All weights remain positive. [Independent refits](checks/baseline/windows.py) give these changes in the fitted two-component velocity, at the same formal errors.

| Fit | Change in velocity, m/s |
|---|---:|
| H | 27.37 |
| E | 14.57 |
| G | 28.46 |

This is a constructive non-uniqueness example. Weights this different need not have occurred. In the simulated ensemble the two weight choices alone gave 3 and 6 false rejections in 605 groups of 800. A change for an individual orbit does not itself prove a large change for the population.

## Could there be enough pairs?

At 150 pc, 8,000–12,000 AU covers 53–80 arcseconds. [Gaia's joint solution](https://arxiv.org/abs/2612.05719) is for pairs out to 4 arcseconds. A wider pair can have two individual solutions. Their covariance, common frame, effective times and probability of surviving the match require evidence.

The approximate Hipparcos V limit is 12.4. Applying [Benedict et al., Eq. 10 and Table 12](https://arxiv.org/pdf/1608.04775#page=62) to unobscured main-sequence examples gives apparent V about **16.72** for 0.4 solar masses and **14.91** for 0.6 at 150 pc. There is intrinsic scatter. The assigned precision should be read as an information experiment.

A simultaneous rescaling of every orbital length and the distance by a factor c, every mass by its cube and every velocity by c preserves angular positions, periods and scaled velocities. It also preserves our selection if we scale the physical cuts, inner amplitudes and assigned mass consistently. For example, a total mass of four gives a distance of about 238 pc. The physical accelerations change, so this cannot silently stand in for a test at a given gravitational acceleration. It supplies no evidence of luminosity, selection or precision.

[Shaya and Olling](https://arxiv.org/abs/1007.0425) found about 220 high-probability companions over 0.01–1 pc in a 100 pc Hipparcos study. [Makarov and Fabricius](https://arxiv.org/pdf/2109.11951#page=3) used 6,306 matched doubles and retained 248 for a different mass-ratio analysis. These samples have different populations and motion-dependent filters. They cannot be added or treated as independent attempts in this experiment.
