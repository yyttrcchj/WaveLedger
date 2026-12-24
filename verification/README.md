# Verification fixtures

[Header examples](fixtures/headers/README.md) exercise format identification. [Upstream logs](fixtures/upstream_logs/README.md) exercise the connection between a calculation and its exported wavefunction. These parser fixtures are separate from the [numerical validation suites](../validation/README.md).

For an offline numerical check, run `python reviewer/run.py` at the source root. For a correspondence check, run `python reviewer/trajectory.py`. Compare observed output with [endpoint decisions](../reviewer/expected.txt) and [trajectory flags](../reviewer/trajectory-expected.txt).
