require "./geohash/geohash"

# Zero-dependency pure-Crystal Base32 and 64-bit integer Geohash library.
#
# Provides fast Morton-interleaved encoding and decoding between WGS84
# `(latitude, longitude)` coordinates and either standard Base32 geohash
# strings (precisions `1..12` for encoding, arbitrary length for decoding and
# neighbor calculation) or 64-bit unsigned integer geohashes (`UInt64`,
# interleaving 32 longitude bits and 32 latitude bits).
#
# All operations are pure and stateless, making them safe for concurrent use
# across fibers and parallel threads under `-Dexecution_context`. Invalid
# coordinates, precisions, Base32 characters, or compass directions raise
# `Geohash::Error`.
#
# ### Example
#
# ```
# require "geohash"
#
# # Base32 encoding and decoding
# hash = Geohash.encode(37.7749, -122.4194, precision: 9) # => "9q8yyk8yt"
# lat, lon = Geohash.decode(hash)
# bounds = Geohash.decode_bounds(hash)
# bounds.contains?(37.7749, -122.4194) # => true
#
# # Compass neighbors
# Geohash.neighbor("ezs42", :n)  # => "ezs48"
# Geohash.neighbors("ezs42")[:w] # => "ezefr"
#
# # 64-bit integer geohash (order-preserving with Base32)
# u64 = Geohash.encode_u64(0.0, 0.0)                 # => 0xC000_0000_0000_0000_u64
# Geohash.decode_u64_bounds(u64).contains?(0.0, 0.0) # => true
# ```
module Geohash
  # Semantic version of the `geohash` shard.
  VERSION = "0.1.0"
end
