# Gene Regulatory Networks

Exploratory sample-level TF–target association networks and predefined target-set expression scores. Independently implemented with AI assistance as a portfolio demonstration; not original manuscript code or a reimplementation of SCENIC, AUCell, RcisTarget or GENIE3.

![Synthetic demonstration](results/synthetic_demo/preview.png)

## Usage

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python -m unittest discover -s tests -v
python examples/generate_synthetic.py
python src/networks.py --expression examples/synthetic_expression.csv --pairs examples/synthetic_pairs.csv --out results/synthetic_demo --synthetic
```

## Inputs and outputs

Input expression CSV: unique `sample_id` rows representing independent sample units, gene columns containing finite, appropriately normalized expression values. Candidate pairs CSV: unique `tf,target` rows provided by the analyst. At least four samples are required as a computational guard, not as a recommendation for study power. Outputs: association table, predefined target-set scores, network degrees, summary and preview. See [methods](docs/METHODS.md).

## Scope and limitations

The network is a directed display of prior candidate TF–target pairs, weighted by descriptive Spearman correlation. Correlation does not establish regulatory direction, binding, causality or significance. Target scores are unweighted mean standardized expression, not AUCell scores or validated TF activity. Synthetic examples are not experimental data. No multiple-testing inference is performed. Use independent validation before scientific interpretation.

## Related research

[EBV foundation-model atlas](https://github.com/Thangameeran/EBV-foundation-model-atlas) — separate manuscript-associated resource. No original data or unpublished project code is included here.

Software licensing pending author approval.
