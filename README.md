# Calibrated crack-arrival forecasts

Code and result tables accompanying *How prefix calibration changes the value of fracture-mechanics updates in riveted-joint crack forecasts*. Citation metadata lists all seven authors.

## Run the checks

    python -m pip install -r requirements.txt
    python verify.py

The first command installs the recorded numerical environment. The verification checks SHA-256 hashes and recalculates the same-node reversal, the two contributions to the change in ranking, the enclosure counts, the fixed-exponent and donor comparisons, and the crossing control. For a specimen-level check of the finite arrival-time ratio, run:

    python restore_virkler.py --out Virkler48.csv
    python verify.py --virkler Virkler48.csv

The second route performs 51,072 quadrature comparisons on the two target prefixes after reconstructing the specified 48 specimens from the upstream R object. The file is fetched from a pinned revision of https://github.com/SimoneHermann/hierRegSDE . The original experimental study is https://doi.org/10.1115/1.3443666 . The NASA/PHM lap-joint data are identified at https://catalog.data.gov/dataset/fatigue-crack-growth-in-aluminum-lap-joint and https://data.phmsociety.org/2019datachallenge/ .

## Data layout

The data directory contains author-calculated diagnostics. Enclosure rows count eligible length stations in each replay. Error rows give the held-out target and mean percentage error in cycles remaining. The four observer rows contain inferred increments and available forecast errors. The synthetic crossing control has four inspection stations. The journal supplements S1–S4 provide the fuller engineering data, solver decks, frozen inputs and reconstruction procedures.

See RIGHTS.md and FILE_PROVENANCE.tsv for reuse conditions and SHA256SUMS.txt for byte-level verification.
