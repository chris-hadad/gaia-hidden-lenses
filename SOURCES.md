# Sources and scope

[Guide](README.md) · [Experiment](EXPERIMENT.md) · [Checks](checks/README.md)

## Second edition · 20 December 2026

During review we added the small residual errors to the plateau comparison. That produced an exact equality, including an example with three lost pairs inside the detector allowance alone. We then found a different plateau that needs no error at the shifted clock. The new control in the calculator shows this second construction. We also clarified that detector tolerances refer to the fixed external brightness unit in each band.

[Pulse experiment](FLASH.md) · [Rotating surfaces](LIMB.md) · [A grazing region](GRAZING.md)

This edition adds the speed limit for a rotating surface, the cost of a grazing flash, six two-color comparisons, a sensitive detector threshold, a [new calculator](pulse.html) and [a separate numerical check](checks/check_pulse.py). The [earlier guide](BLEND.md) and both its experiments remain available. The clock demonstration compares equal-height, equal-area shapes. The rotating-surface comparison has different alternatives.

Our first test paid for arbitrary curvature changes at the maximum rate. The sharper proof keeps track of the same material in two terms at the limb. A design correction put a hypothetical slower confirmation channel on a single clock across all trigger times. No confirmation-channel samples enter this table. We chose the detector settings on opposite sides of 80% after investigating the model. No trial on real data or claim of priority.

* [Limbach and colleagues](https://doi.org/10.3847/2041-8213/aec003) and [Ju and colleagues](https://doi.org/10.3847/2041-8213/aec1d9) describe a young population with infrared variations and candidate flares. The [survey methods](https://arxiv.org/html/2612.13877v1) motivate the approximate sampling and noise scales. The [companion study](https://arxiv.org/html/2612.15026v1) uses visual checks, detrending and flare models. The papers concern overlapping observations. We did not reanalyze those events or transfer their rate to older objects.
* [L and T dwarfs](https://arxiv.org/abs/1411.3051), [Y dwarfs](https://arxiv.org/abs/2606.26411) and [rapid rotators](https://arxiv.org/abs/2103.01990) motivate the competing signals. Some reported periods are near an hour. Two hours is a hypothetical subgroup limit. [Patchy atmosphere models](https://arxiv.org/abs/1406.0863) and [contribution functions](https://arxiv.org/abs/2609.19339) motivate different maps in the two bands. They supply no guarantee of the intensity or rate limits.
* [Longitudinal mapping](https://arxiv.org/abs/0803.3622), [harmonic visibility](https://arxiv.org/abs/1304.6398) and [stellar surface degeneracies](https://arxiv.org/abs/2102.00007) give background. We ask which measurements are possible over a class of maps, without claiming to recover a unique one.
* [STScI's NIRCam time-series guide](https://jwst-docs.stsci.edu/jwst-near-infrared-camera/nircam-observing-modes/nircam-time-series-observations), [noise guide](https://jwst-docs.stsci.edu/methods-and-roadmaps/jwst-time-series-observations/jwst-time-series-observations-noise-sources) and [ramp fitting](https://jwst-pipeline.readthedocs.io/en/stable/jwst/ramp_fitting/description.html) explain the distinction between simultaneous measurements, individual reads and fitted rates. We credit the JWST documentation and pipeline teams. Box averages and response limits are hypothetical. We make no performance claim for JWST.

Chris Hadad commissioned this research and controls publication. OpenAI Codex designed and implemented the comparisons, derived the bounds, checked the results and wrote the reader. A separate Codex agent contributed a mathematical approach to grazing visibility. Additional Codex agents challenged the design and results. These are checks within one AI-assisted project, without external peer review. No mission data, archive software or third-party artwork was used.

## First edition · Finding a faint source

**First edition, 20 December 2026.** This is a synthetic methods study motivated by the search for cold brown dwarfs. The new material includes an exact optical example, numerical limits for a different experiment with known optics, the independent checker and an offline calculator. No sky search, additional instrument measurement or empirical confirmation is reported.

## The astronomical question

[Cepeda-Arroita and Rebolo](https://arxiv.org/abs/2611.37777) report a motion-independent search for cold brown dwarfs among 708,947 red WISE sources more than ten degrees from the Galactic plane. [The selection and fitting method](https://arxiv.org/html/2611.37777v1) motivate a different question. Can the central light of an unresolved blend be recovered even when the source has no separate catalogue entry?

The Galactic plane has seen many searches. Examples include [early near-infrared selection](https://arxiv.org/abs/astro-ph/0308333), [UKIDSS proper motions](https://arxiv.org/abs/1406.6698) and [more recent multiband selection](https://arxiv.org/abs/2607.26332) reaching some low latitudes. [Gagné and collaborators](https://arxiv.org/abs/2604.22012) developed an extensive SPHEREx library and extraction method. We make no claim that a population is unexplored.

[The observed spectral sequence](https://arxiv.org/abs/2607.00543) motivates comparing the short-wave peaks and the window around four microns. [Interstellar ice and emission structure](https://arxiv.org/abs/2603.12390) can complicate those measurements. [Work on spectral confusion](https://arxiv.org/abs/2510.01410) distinguishes the effects of uncatalogued light from overlap among modeled sources. The artificial spectra here intentionally simplify the physics. No numerical spectral template was taken from these sources.

## Instrument

* [NASA/IPAC release history](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-releases/) and [data products](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-products/) describe the relationship between survey images and the all-sky cube. The first release cube has two empty slices among 102 numbered channels. Our 102 hypothetical native placements per pass do not describe complete observed coverage.
* [SPHEREx Explanatory Supplement](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/SPHEREx_Expsupp.pdf), version 2.1 of 10 November 2026, Table 2 and pages 8–9, 13–14, 22 and 58–63, supplies the nominal design, survey reversal, half-channel shift and distinction between the pixel response and the optical core. [Ground calibration](https://arxiv.org/abs/2602.09139) explains why the actual bandpass is more complicated than our uniform average.
* [Survey planning](https://arxiv.org/html/2508.20332v1), Figure 5, gives a **simulated planning** completeness of 99.54% for the cited pass. [Mission performance](https://arxiv.org/html/2511.02985v1), Figure 19, bases a sensitivity calculation on four observations and a median background excluding the Galactic plane. We do not use that calculation as a measured noise model for a crowded region.

We thank the NASA/IPAC Infrared Science Archive, operated by Caltech, and NASA's SPHEREx project at the Jet Propulsion Laboratory and Caltech for public technical documentation. [Archive terms](https://irsa.ipac.caltech.edu/data_use_terms.html) and [mission acknowledgments](https://irsa.ipac.caltech.edu/Missions/spherex.html) apply to future use of their products. This branch contains no mission data, archive software, catalogue extracts or borrowed images.

## Method and credit

The use of image location and width to separate light is established in [spectroastrometry](https://arxiv.org/abs/astro-ph/0408284). [Blind deconvolution](https://arxiv.org/abs/2006.11160) studies closely related difficulties in estimating a scene and a point spread function together. [Luo and Zhang](https://www.numdam.org/articles/10.1016/j.crma.2003.11.028/) discuss moment bounds on the first zero of a characteristic function. The proofs here are self-contained applications. No priority claim.

Chris Hadad commissioned the research program and controls publication. OpenAI Codex developed the model, proof, numerical calculations, verification, text and graphics. Separate Codex agents provided an abstract mathematical check and critical reviews. The calculations and checking code use different computational paths within one AI-assisted project. There has been no external peer review.

The calibration optimization followed an initial, looser construction that equated total flux. We retained the distinction between an exact equality with uncertain blur and a numerical bound with fixed optics. No optimization or visual result was tested on observations. The [checks](checks/README.md) give the assumptions needed to reproduce the numbers.
