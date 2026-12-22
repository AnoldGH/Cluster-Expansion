# Bundled C++ headers

The Makefile tracks the following headers as build dependencies.
The HDF5 C and C++ libraries are supplied by the build environment.

| Header | Upstream source | License |
|---|---|---|
| CLI11.hpp | [CLI11 v2.4.2 single-header release](https://github.com/CLIUtils/CLI11/releases/download/v2.4.2/CLI11.hpp) | [BSD-3-Clause](CLI11.LICENSE) |
| json.hpp | [nlohmann/json v3.11.3 single header](https://raw.githubusercontent.com/nlohmann/json/v3.11.3/single_include/nlohmann/json.hpp) | [MIT](json.LICENSE) |
| mio.hpp | [mio 8b6b7d8](https://github.com/mandreyel/mio/blob/8b6b7d878c89e81614d05edca7936de41ccdd2da/single_include/mio/mio.hpp) | [MIT](mio.LICENSE) |
| xxhash.h | [xxHash v0.8.3](https://github.com/Cyan4973/xxHash/blob/v0.8.3/xxhash.h) | [BSD-2-Clause](xxhash.LICENSE) |

When upgrading, update the matching license and source link, then run `make test`.
