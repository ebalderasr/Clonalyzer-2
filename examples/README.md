# Synthetic demonstration

[`synthetic-demo.csv`](synthetic-demo.csv) is a Batch-mode example for learning
the interface and reproducing the manual screenshots. **Every number is generated
from constants and arithmetic in [`generate_demo.py`](../scripts/generate_demo.py).**
No measurements, historical projects or external datasets are used.

The file contains three arbitrary groups, three replicates per group and nine
timepoints from 0 to 192 h. The first row identifies its synthetic provenance;
the analyzer detects the actual headers on the second row.

## Try it

1. Download the CSV and open [Clonalyzer 2](https://ebalderasr.github.io/Clonalyzer-2/).
2. Upload the file and keep **Batch** and **Integral balance** selected.
3. Leave cytometry off, or optionally select only GFP to explore its generated values.
4. Click **Analyze data**. The manual uses the default 0–96 h and 96–192 h windows.
5. Use **Reference** as the control. Statistics are initially off; the comparison
   screenshots enable **Compare to control** with **Welch + Holm**, α = 0.05.

Regenerate the exact CSV with `python3 scripts/generate_demo.py`.

These values illustrate software behavior. Their curves, differences, error bars
and statistical results are not experimental findings or validation evidence.
