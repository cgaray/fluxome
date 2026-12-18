# fluxome-mcp

Fluxome's analyses as [Model Context Protocol](https://modelcontextprotocol.io) tools, over stdio. Agents read local SBML, COBRA JSON and COBRA `.mat` models, run FBA and its relatives, and can save edited models to new files.

```sh
cargo install --path crates/fluxome-mcp
```

```json
{ "mcpServers": { "fluxome": { "command": "fluxome-mcp", "args": ["--root", "/path/to/models"] } } }
```

## Tools

| Toolset | Tools |
|---|---|
| `inspect` | `describe_model`, `search_model`, `get_entities`, `check_model` |
| `analyze` | `optimize_fluxes`, `run_pfba`, `compute_flux_ranges`, `simulate_deletions`, `sample_fluxes`, `compute_envelope`, `compute_phase_plane`, `simulate_dfba`, `simulate_community` |
| `design` | `find_minimal_medium`, `fill_gaps`, `design_knockouts` |
| `context` | `run_eflux`, `run_gimme`, `run_imat`, `find_consistent_reactions` |
| `write` | `write_model` |

Every tool except `write_model` is read-only. `write_model` only creates files: it refuses a path that exists.

## Options

| Option | Environment | |
|---|---|---|
| `--toolsets inspect,analyze` | `FLUXOME_MCP_TOOLSETS` | List only these toolsets. |
| `--read-only` | `FLUXOME_MCP_READ_ONLY=1` | Hide `write_model`. |
| `--root DIR` | `FLUXOME_MCP_ROOT` | Read and write only inside `DIR`; relative paths start there. |
| `--solver NAME` | `FLUXOME_SOLVER` | The LP solver, if this build has more than one. |
| `--list-tools` | | Print the `tools/list` result for these options and exit. |

Hidden tools are not listed, cannot be called, and are not mentioned in the server's instructions.

## Results

Results are compact JSON: numbers have six significant digits, empty fields are left out, and long lists are sorted (largest fluxes, widest ranges and most harmful deletions first) and cut at `limit`, with an `*_omitted` count. A result over 60 KB is refused with a hint to ask for less.
