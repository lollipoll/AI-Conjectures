# Can four projections settle connectivity on a sandstone image?

A pilot on measured geometry. The input is Jaehong Chung's segmented X-ray CT image of one Berea sandstone specimen. We calculate ideal line counts from small square regions of its 2D slices and ask whether every binary image consistent with those measurements has the same left-to-right connectivity. The word *certified* below always refers to the exact 2D measurement model. [Chung's data, CC BY 4.0](https://doi.org/10.5281/zenodo.15237327) · [Acquisition and phase labels, §3.2](https://arxiv.org/html/2504.06604v1#S3.SS2)

## Result

Four views settled the crossing decision in **all 192 windows**. The segmented reference images contained 23 with an open passage and 169 with none. All certified labels agreed with their references. The fifth-view policy had zero eligible sandstone windows, so its performance on this material remains unmeasured. On the constructed 7 × 7 control pair, four views admitted both answers, and either the selected fifth view or the fixed fifth view certified the correct answer for each member.

| Available views | Certified open | Certified blocked | Ambiguous | Solver unresolved |
| --- | ---: | ---: | ---: | ---: |
| Columns and rows | 12 | 164 | 16 | 0 |
| Add x − y | 19 | 167 | 6 | 0 |
| Add x + y | 23 | 169 | 0 | 0 |

In the follow-up, **the elementary rule alone decided all 176 two-view certificates**. Of the remaining 16 windows, the third view settled 10 and the fourth settled six. For those 16, the CSV includes pairs of alternative maps showing why rows and columns alone could give the wrong decision. Across all 192 windows, four views uniquely determined the binary image in 191. The remaining image admitted another reconstruction with the same blocked status. [Tile data and individual results](berea-tiles.csv)

Measuring views independently for each window under that fixed stopping rule would use 406 window projections compared with 768 for four per window. When the scanner measures every window simultaneously, those totals do **not** count physical exposures: some windows still needed all four directions. This pilot establishes no scanner-time saving or estimate of rock permeability.

## Evaluation chosen before viewing tile results

- Use three axial slices at one-quarter, one-half and three-quarters of the volume depth. In each slice use 64 nonoverlapping 16 × 16 windows, one at the center of each cell of an 8 × 8 grid covering the central half of the image in each dimension. Include all 192 windows, even uniform ones.
- Give the classifier only the four projection vectors. Test whether a left-to-right open crossing is feasible, then whether a blocked image is feasible. Distinct answers are *certified open*, *certified blocked*, *ambiguous* (a witness for both), or *unresolved* (insufficient computation). Verify returned witnesses independently by flood fill and by recalculating every input line sum. Compare the verdicts with the original segmented windows after inference.
- For each ambiguous window, simulate a fifth projection from four candidate directions with line labels x + 2y, x − 2y, 2x + y and 2x − y. Select the direction maximizing the total absolute difference between the two opposite-verdict witnesses' projected counts, breaking ties in the listed order. Compare with always measuring x + 2y. Both policies receive one full projection. Retest feasibility after receiving its counts. Resolving one witness pair alone does not establish that the decision is settled.
- Report every window, the four-view counts and the paired fifth-view results. The 192 windows belong to one physical specimen. The scans are computed from its segmentation. The measured outcome is a 2D crossing within the window. Ground-truth 3D permeability, scanner noise and physical acquisition costs are outside this experiment.

**Follow-up prompted by the four-view results.** Every observed four-view input certified a decision. To learn whether certification could save a view, compare a fixed sequence on the same windows: columns and rows first, then x − y, then x + y. Stop as soon as the crossing is certified. Also count certificates obtained by the elementary rule that an empty column blocks every route and a completely open row provides a route. Separately test whether another binary image fits the four views, even if its crossing status is identical. These comparisons are exploratory.

## How the decision is checked

Each pixel is an unknown bit subject to the supplied line counts. One solver problem requires an open left-to-right crossing; a second requires its absence. This is encoded using boundary-reachable sites and the square-grid equivalence between an open four-neighbor left-to-right crossing and the absence of a closed eight-neighbor top-to-bottom barrier. The solver reports infeasibility when all assignments for that class are ruled out. Its deterministic time limit is 1.0 per solve with one worker and random seed 0. A time limit without a witness yields an unresolved result. The code checks each feasible witness by independent four-neighbor flood fill and recomputed projections. The uniqueness follow-up excludes the reference bitmap and solves the measurement constraints again.

For a small independent test, we enumerated all 512 possible 3 × 3 sheets and collected the true sets of crossing outcomes by scan signature. The solver classifications agreed for all 328 two-view, 504 three-view and 512 four-view signatures.

## Reproduce

The included CSV contains the complete 192 reference masks. From the project root run

```sh
uv run --isolated --with ortools==9.15.6755 --python 3.12 --no-project python -B math/pilot/sandstone.py math/pilot/berea-tiles.csv > /tmp/berea-replay.csv
cmp math/pilot/berea-tiles.csv /tmp/berea-replay.csv
```

The replay reads only the coordinates and reference bitmaps from the CSV. It recomputes all projections, witnesses and verdicts. To repeat the extraction, supply the archive member `data/B1M1_CT_binary_8.02um_8bu_748x748x1234.raw` as input instead. Its SHA-256 is `3c0181468fe72bee48370f6bbe97e602f3c4404ad70ad08bda6269c1708d8ee1`. The raw volume has shape (1234, 748, 748) in (z, y, x) order, with x varying fastest. Pore is encoded as 0. Voxel width is 8.02 µm. The sampled z indices are 308, 617 and 925. In the CSV, x and y give the zero-based upper-left coordinate, and bit 16y′ + x′ of each hex mask is 1 at an open pixel in local coordinates. [Source archive](https://zenodo.org/records/15237327) · [Authors' image loader](https://github.com/jh-chung1/ImgRegister2Dto3D/blob/main/utils/img_processing.py)

**Data attribution.** The reference masks are crops adapted from Jaehong Chung's *Dataset for: Image registration of 2D optical thin sections in a 3D porous medium: Application to a Berea sandstone digital rock image*. We selected windows, inverted the phase bit to mark open pixels with 1, packed them into integers and added analysis columns. The adapted reference data are distributed under [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/). [Original dataset](https://doi.org/10.5281/zenodo.15237327)

## A test of practical value

A useful next study would replay archived **instrument projections** for whole held-out specimens. Set the target decision in advance, calibrate the detector response and noise against repeat measurements, and use a high-view reference or an independent continuity measurement. Compare an early-stopping certifier with the lab's fixed acquisition protocol and a simple stopping rule. Count wrong certificates, unresolved specimens, physical views, and total time, including computation. The practical success condition is fewer physical views or less total time at a prespecified acceptable error rate, with comparable coverage. Acquisition protocols in one published rock-imaging study used 400–4,500 views, illustrating the difference in scale from this ideal pilot. [Salek & Beckingham, *Effect of X-Ray Computed Tomography Imaging Parameters on Quantification of Petrophysical Properties*](https://doi.org/10.1029/2023EA003095)

One independently sourced test specimen is already available. Balcewicz, Ruf, Steeb and Saenger released original Ruhr sandstone radiographs at 0.2° increments, dark and open-beam images, and a companion dataset of segmented subvolumes. This makes detector calibration and a held-back angle comparison possible without booking a scanner. It still requires a model of their acquisition geometry and additional specimens to assess generalization. [Original projections and calibration frames](https://doi.org/10.18419/DARUS-1152) · [Reference subvolumes](https://doi.org/10.18419/DARUS-1435)
