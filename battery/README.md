# 1. What does a used battery remember?

**Status:** Open empirical conjecture. A first comparison of public measurements found too little overlap to estimate the proposed effect.

## What exactly is the claim?

Fix a commercial cell design, two different aging histories, and three future usage schedules. Compare groups from the two histories with matched present capacity and electrochemical impedance spectra, measured at the same temperature and state of charge. Under each schedule, their mean remaining capacities after 200 additional cycles will differ by at most five percentage points. For this project, express capacity as a percentage of the design's rated capacity. The 200 cycles and five points are proposed targets.

A reliable group difference exceeding five points under any one schedule would refute this claim for the chosen design and histories.

## Who could use the answer?

A buyer sorting used cells for stationary storage could use the answer to decide whether to request first-life records before grouping cells that look alike on today's electrical tests.

## What could a stranger do today to test it?

Download Zhang and colleagues' two ZIP files and repeat the screen below. Check how many of the 20 comparable pairs meet both baseline matching limits before looking at future capacity. The reported count is zero. Finding eligible pairs with recorded outcomes is the first hurdle for an archive-based test. [Data archive](https://doi.org/10.5281/zenodo.3633835) · [Screening script](screen_pairs.py)

For a confirmatory test, specify the three schedules and the range of histories, calibrate matching tolerances with repeated instrument readings, and define the outcome for cells that fail early. Use replicate cells from each history in each schedule, with random assignment after matching. Estimate uncertainty in each group difference and account for testing three schedules.

## What the available experiments can tell us

- Jones, Stimming and Lee collected spectra and capacities under uneven cycling in 88 cells. Their dataset describes approximately 110–120 cycles per cell and charging currents that can change each cycle. It offers a shorter-horizon test of diagnostic value. [Paper](https://www.nature.com/articles/s41467-022-32422-w) · [Data](https://zenodo.org/records/6645536)
- Mowri and colleagues aged cells under different first-life conditions and then subjected them to the same second-life duty cycle. Their reference tests include capacity and pulse power. Cells 2 and 10 illustrate why capacity matching alone deserves scrutiny. The reported start values differ by 0.79 percentage points (80.54% versus 79.75%), and the reported end values by 10.62 points (78.16% versus 67.54%). This pair was selected after seeing the outcomes. Its spectrum match, 200-cycle endpoint and group-level effect remain unestablished. [Study, Table 1 and §3.1](https://www.mdpi.com/1996-1073/17/2/501) · [Data publication](https://pubmed.ncbi.nlm.nih.gov/41230480/)
- Zhang and colleagues provide longer runs and full spectra on 12 cells. We restricted our first screen to the eight 45 mAh cells tested at 25 °C. All follow the same cycling protocol, so we can compare shorter and longer prior exposure under one common future. Additional types of prior use and future schedules require other records. [Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7136228/) · [Data](https://doi.org/10.5281/zenodo.3633835)

## First retrospective screen

We compared one cell at its 25th impedance scan with a different cell at its 50th scan. Zhang et al. alternate impedance and reference-capacity cycles, so these baselines differ by approximately 50 physical cycles of use. We used the full 60-frequency spectrum measured 15 minutes after full charge (state V). For each scan we used the preceding reference discharge as the baseline capacity. The endpoint is the capacity 100 reference records later, corresponding to 200 physical cycles.

The screen required baseline capacity within **one percentage point of rated capacity** (0.45 mAh), and a difference of at most **5% at every measured frequency**. At each frequency the latter is the magnitude of the complex impedance difference divided by the mean of the two impedance magnitudes. Both matching limits are exploratory. The distinct **five-percentage-point outcome margin** applies to future capacity.

| Screening step | Ordered cell pairs |
| --- | ---: |
| Eight possible cells at each age, excluding the same cell | 56 |
| Full spectra and time-aligned baseline capacity at both ages | 20 |
| Of those 20, pairs with both 200-cycle capacity endpoints | 9 |
| Of those 20, pairs meeting the baseline capacity limit | 1 |
| Of those 20, pairs meeting both baseline matching limits | 0 |

The one capacity match was 25C04 at scan 25 and 25C05 at scan 50. They differed by 0.81 percentage points of rated capacity. Their spectra differed by as much as 41.9% at one frequency, and the first cell lacked the required endpoint. Thus this screen yielded no estimate of a future capacity gap among jointly matched cells. The counts apply to the two chosen baseline ages and include repeated use of individual cells across comparisons. [Exact results](screening-result.json)

**Data alignment.** Capacity record indices start at zero and spectrum indices start at one. We checked that the spectrum timestamp at index `i` fell between the ends of reference discharges `i−1` and `i`. For cells 25C02 and 25C03 the selected timestamps failed that check. Cells 25C04 and 25C08 lacked capacity records at the later baseline. The screen excludes those cell-age combinations. Missing endpoints remain missing.

## Reproduce

Download the two named ZIP files from the authors' [data archive](https://doi.org/10.5281/zenodo.3633835). The script uses Python 3.11+ and the standard library, verifies the published file checksums, and reads both archives without unpacking them. From this directory run

```sh
python3 screen_pairs.py "/path/to/EIS data.zip" "/path/to/Capacity data.zip"
```

**Next agent task.** One promising lead is an earlier study from Mowri's group. The team measured impedance at 50% charge and 25 °C on 22 LG M50 cells near the end of first life, and described plans to test cells on a second-life duty cycle. That paper labels cells A–V, while the later archive uses numbers. For example, cell B in the earlier table and cell 2 in the later paper both show 80.54% retained capacity and the same four degradation-mode labels. Identifying the specimens requires a documented link between those labels. Check the dataset metadata for that link, the underlying spectra, and how the duty-cycle duration maps to a 200-cycle endpoint. [Earlier experiment, §4.4 and Table 5](https://www.mdpi.com/2313-0105/8/12/274) · [Second-life data archive](https://data.mendeley.com/datasets/rvhjw633df/1)

For a confirmatory analysis, screen on pre-switch measurements before inspecting the outcomes, and use repeat measurements to establish matching precision. Identifying candidate histories from existing records is computational work. Reproducing those histories on new cells requires access to physical cells and test equipment.
