# Five nights or eight?

[Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md) · [Cosmic distances](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md) · [Infrared](https://github.com/chris-hadad/gaia-hidden-lenses/blob/infrared/README.md) · [Wide pairs](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/README.md) · **Moving objects**

**A test of three artificial orbits** · [Try the calendar](#try-the-calendar) · [Read the argument](#read-the-argument)

[**Read the preprint**](paper/five-nights.pdf) · [Cite the DOI](https://doi.org/10.5281/zenodo.25530700) · [Hexagon v1](https://hexagonmath.org/2612.06041v1)

One faint body could be following any of three paths. On the same
night next year, two of the paths lead to almost exactly the same
place. The third leads somewhere else. An archive contains 43 useful
nights from this year. How many do you need to read to tell where
to look?

**Five if you choose as you go. Eight if you choose in advance.**
Those are the minimum numbers in this particular experiment.
The cost is the number of distinct nights read from the archive.
The order can run backward in time.

## Which result do you want to check?

* **Original experiment, known brightness.** [Calendar checks](checks/README.md) and [the five-night rule](ADAPTIVE.md).
* **Preprint, unknown brightness above a floor.** [Run the paper checks](paper/README.md#run-the-checks), [find a claim](paper/PROOF.md) or [inspect the editable source](paper/main.tex).

**New in the paper.** Five still suffice if any night can be
brighter than a known minimum and the background noise stays
fixed. The new rule adds the same random number to two scores
before rounding them. It guarantees over 80.14% power for each
rival with fewer than 0.989% false alarms. The original rule
below assumes known light. [What changed](paper/PROOF.md).

![Different nights distinguish different orbits. The first alternative is easiest to see early, the second near the middle. A mixed calendar samples both regions.](nights.svg)

The two possible destinations are about 21 arcseconds apart. Call
the first location the reference and the second the alternative.
The rule must choose the alternative at most 1% of the time if the
reference is right, and at least 80% of the time **for each** of the
two other orbits. These probabilities include every way the rule can
choose its nights.

| How the nights are chosen | What falls short | What works |
|---|---|---|
| In advance, even at random | Any seven give at most 79.1% power against the harder of the two alternatives | A fixed eight give at least 82.7% |
| Using earlier readings | Even four with fully adaptive choices give less than 78% | A five-night rule gives at least 80.16% |
| Using one decision after three readings | The same seven-night limit applies to choices fixed in advance | A simple six-night rule gives at least 80.34%, even with changes in brightness above the specified floor |

The first two rows describe the original comparison with known
light levels. The last row gives a simpler alternative. An error
of **0.01 magnitude** in the wrong direction breaks both guarantees
of the original five-night rule. [What survives calibration error](BRIGHTNESS.md).

## Why the timing matters

One rival hides near the middle of the season. The other hides near
the ends. Measuring only the easiest part of either track can make
the other almost impossible to distinguish. The original five-night rule
keeps two scores, one for each rival. Whichever is ahead tells
the rule which set of nights to use next. The final decision
accounts for how those scores changed the choice.

The model uses gravity, observer motion, light travel time, a
finite shutter and light spread across pixels. All images are
specified by probability laws. No object was found, no archive was
searched and no actual telescope is claimed to meet these assumptions.
Knowing the three possible orbits in advance is a substantial gift.

## Try the calendar

[Download the branch ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/moving-objects.zip),
unpack it and open [nights.html](nights.html) in a browser.
Nothing leaves your computer. Compare center, ends and mixed
dates. Try a calendar of your own. The display shows a lower
and upper bound for each fixed choice, not an estimate from
observations.

## Read the argument

1. [The experiment](EXPERIMENT.md) gives the paths, dates, detector and assumptions.
2. [Why seven fixed nights cannot work](FIXED.md) uses one price for false alarms and a short calculation with 43 numbers.
3. [Why five adaptive nights suffice and four cannot](ADAPTIVE.md) includes the full choice rule and a bound against all strategies.
4. [Unknown brightness](BRIGHTNESS.md) gives the six-night alternative and a failure test.
5. [Numerical checks](ERRORS.md) separate error in the orbits, probability integrals and integer sums.
6. [The original checks](checks/README.md) include a short standard-library check and a longer calculation with NumPy.
7. [The preprint proof](paper/PROOF.md) and [separate commands](paper/README.md#run-the-checks) cover five nights even with variable brightness above the floor.

[Prior work](SOURCES.md) · [Credit and AI assistance](AI-ASSISTANCE.md)

Chris Hadad (2026). *Five nights or eight? A finite adaptivity gap for predicting a moving point*. Preprint, 22 December. [doi:10.5281/zenodo.25530700](https://doi.org/10.5281/zenodo.25530700). [Evidence and citation guide for all five topics](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/RESEARCH.md)
