# geohash

Zero-dependency pure-Crystal Base32 and 64-bit integer Geohash library.

## Features

- **Base32 Geohash encoding & decoding:** `Geohash.encode(lat, lon, precision = 9)`, `Geohash.decode(hash)`, `Geohash.decode_bounds(hash)`, and `Geohash.decode_bbox(hash)` (`{min_lon, min_lat, max_lon, max_lat}`).
- **Structured `Geohash::Bounds`:** exposes `min_lat`, `max_lat`, `min_lon`, `max_lon`, `#center`, `#lat_error`, `#lon_error`, `#contains?`, and `#to_bbox`.
- **Compass neighbors:** `Geohash.neighbor(hash, direction)` and `Geohash.neighbors(hash)` for all 8 directions (`:n, :ne, :e, :se, :s, :sw, :w, :nw`) with seamless antimeridian (±180°) wrapping.
- **64-bit integer geohashes:** `Geohash.encode_u64(lat, lon)`, `Geohash.decode_u64(hash)`, and `Geohash.decode_u64_bounds(hash)` using Morton bit-interleaving (32 lon bits + 32 lat bits) for fast spatial sorting and indexing.
- **Strict validation & concurrency safety:** validates finite coordinates, coordinate bounds, precision (`1..12`), Base32 characters (case-insensitive decoding), and directions, raising `Geohash::Error`. Pure stateless operations safe under `-Dexecution_context`.

## Installation

Add this to your application's `shard.yml`:

```yaml
dependencies:
  geohash:
    github: algo-cr/geohash
    branch: main
```

Zero external shard or native C library dependencies required.

## Quick Example

```crystal
require "geohash"

# Base32 encode & decode
hash = Geohash.encode(37.7749, -122.4194, precision: 9) # => "9q8yyk8yt"
lat, lon = Geohash.decode(hash)
bounds = Geohash.decode_bounds(hash)
min_lon, min_lat, max_lon, max_lat = Geohash.decode_bbox(hash)

# Adjacent cells
north = Geohash.neighbor(hash, :n)
all_neighbors = Geohash.neighbors(hash) # => {:n => ..., :ne => ..., ...}

# 64-bit integer geohash (for spatial sorting / B-Tree indexing)
u64 = Geohash.encode_u64(37.7749, -122.4194)
u64_lat, u64_lon = Geohash.decode_u64(u64)
```

## Testing & Benchmarking

```bash
crystal tool format --check src spec bench
crystal spec --verbose
crystal spec -Dexecution_context --verbose
crystal build --release --no-debug -Dexecution_context bench/benchmark.cr -o /tmp/geohash-bench
/tmp/geohash-bench
/tmp/geohash-bench --json
```

## License

MIT
