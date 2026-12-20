# Sources and scope

[Guide](README.md) · [Experiment](EXPERIMENT.md) · [Checks](checks/README.md)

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
