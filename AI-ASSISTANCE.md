# Contributions and review

Chris Hadad set the research direction, requested verification and a reproducible public record, and controls release decisions.

OpenAI Codex developed the analysis, recognized the repeated scan geometry in these examples, recorded predictions, wrote and ran the software and drafted the note. A separate Codex implementation worked from measurement conventions and synthetic fixtures without seeing the earlier estimates. The main analysis compared the reductions and checked the results against the public replay code. The software and text are AI-assisted research products.

For the second edition, Codex compared the image and astrometric coordinate systems, fitted the component profiles, developed the finite-strip example and prepared both the replay and the illustrations. A separate Codex implementation tested the image integration on synthetic inputs without the observations. A Codex reviewer proposed the two-variable example at equal speed and identified a problem with the width adjustment. The analysis extended the example to other speeds and corrected the dilation before reporting the fits.

For the third edition, Codex designed the comparison-star selection, predicted detector differences, developed the clock and calibration bounds, wrote the software and prepared the text and illustrations. A separate Codex analysis using instrument documentation and synthetic examples suggested the three-detector clock comparison. Internal review identified timing information that could be reconstructed from a joint diagnostic, a need to check both products’ exposure gates, and an example where each detector step passes separately but no complete visit passes. The study now reports the steps together as well as individually. The public reader repeats the comparison using a separate binary decoder and a different calculation of the finite fitting bounds.

For the fourth edition, Codex developed the classification and minimum swing for pairs of stars, the parallax example, the three-rate check, the two numerical approaches, the diagrams and the text. A separate Codex analysis worked from a mathematical statement and synthetic examples. It derived a limit on apparent motion and showed how different sampling times can remove it. An internal reviewer highlighted the importance of keeping shared measurement errors together when dropping visits and of accounting for stars with changing brightness. The independent calculations are software checks on the same evidence.

The catalogue, image processing, measurements and published warnings are the work of ESA, Gaia DPAC and the cited authors. Their work supplied both the starting point and important objections. [Credits and references](REFERENCES.md)

Internal AI checks do not establish independent human review, external replication or peer review. Readers can [run the audit](checks/README.md) and inspect the [limits of the evidence](PROVENANCE.md).
