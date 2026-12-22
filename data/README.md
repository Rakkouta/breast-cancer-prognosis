# Data

Extract competition files under `raw/` or set `BCP_DATA_DIR` in the private run. Do not commit competition data.

- `schema.csv`: expected input columns, types and roles.
- `data_dictionary.csv`: variable descriptions; refer to the competition Data page for definitions.
- `synthetic/v2/`: generated input from the independently simulated reference. It uses the same nine-table schema. No competition records or fitted competition models are used.
- `private/synthetic_v2/`: reserved for authorized real-reference synthesis; ignored by Git. All associated results and models also remain under private directories.

The engine learns from the reference development partition only. No local synthetic test CSV is needed; the shared pipeline makes the internal holdout. The coded count margins are not assumed to be a complete clinical coding hierarchy. Neither the independent simulation nor the resulting synthetic data is a validated clinical dataset. Confirm permissions for source material before external release.
