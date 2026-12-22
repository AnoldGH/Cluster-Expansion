# Bundled C++ headers

The Makefile tracks the following unmodified headers as build dependencies.
Both are used only by the executable. The C++ API and static library build
without them.

| Header | Upstream source | License |
|---|---|---|
| CLI11.hpp | [CLI11 v2.4.2 single-header release](https://github.com/CLIUtils/CLI11/releases/download/v2.4.2/CLI11.hpp) | [BSD-3-Clause](CLI11.LICENSE) |
| json.hpp | [nlohmann/json v3.11.3 single header](https://raw.githubusercontent.com/nlohmann/json/v3.11.3/single_include/nlohmann/json.hpp) | [MIT](json.LICENSE) |

When upgrading, update the matching license and source link, then run `make test`.
