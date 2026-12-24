module Geohash
  # Raised when invalid coordinates, precision, geohash strings, or directions
  # are passed to `Geohash` operations.
  class Error < Exception
  end

  # Geographic bounding box of a decoded geohash cell.
  #
  # Stores southern/northern latitude bounds (`min_lat`, `max_lat`) and
  # western/eastern longitude bounds (`min_lon`, `max_lon`) in decimal degrees.
  #
  # ```
  # require "geohash"
  #
  # bounds = Geohash.decode_bounds("ezs42")
  # bounds.contains?(42.6, -5.6) # => true
  # lat, lon = bounds.center
  # min_lon, min_lat, max_lon, max_lat = bounds.to_bbox
  # ```
  struct Bounds
    # Southern latitude bound of this cell in degrees (`-90.0..90.0`).
    getter min_lat : Float64

    # Northern latitude bound of this cell in degrees (`-90.0..90.0`).
    getter max_lat : Float64

    # Western longitude bound of this cell in degrees (`-180.0..180.0`).
    getter min_lon : Float64

    # Eastern longitude bound of this cell in degrees (`-180.0..180.0`).
    getter max_lon : Float64

    # Creates a new geographic `Bounds` with the given latitude and longitude
    # extents in decimal degrees.
    #
    # ```
    # bounds = Geohash::Bounds.new(37.7, 37.8, -122.5, -122.4)
    # bounds.center # => {37.75, -122.45}
    # ```
    def initialize(
      @min_lat : Float64,
      @max_lat : Float64,
      @min_lon : Float64,
      @max_lon : Float64,
    )
    end

    # Returns the center `{lat, lon}` of this bounding box.
    #
    # ```
    # bounds = Geohash::Bounds.new(0.0, 10.0, 20.0, 30.0)
    # bounds.center # => {5.0, 25.0}
    # ```
    @[AlwaysInline]
    def center : {Float64, Float64}
      {(@min_lat + @max_lat) * 0.5, (@min_lon + @max_lon) * 0.5}
    end

    # Returns half the latitude span of this cell (`±lat_error` from `#center`).
    #
    # ```
    # bounds = Geohash::Bounds.new(0.0, 10.0, 20.0, 30.0)
    # bounds.lat_error # => 5.0
    # ```
    @[AlwaysInline]
    def lat_error : Float64
      (@max_lat - @min_lat) * 0.5
    end

    # Returns half the longitude span of this cell (`±lon_error` from `#center`).
    #
    # ```
    # bounds = Geohash::Bounds.new(0.0, 10.0, 20.0, 30.0)
    # bounds.lon_error # => 5.0
    # ```
    @[AlwaysInline]
    def lon_error : Float64
      (@max_lon - @min_lon) * 0.5
    end

    # Returns `true` if `(lat, lon)` lies within or on the boundary of this cell.
    #
    # ```
    # bounds = Geohash.decode_bounds("ezs42")
    # bounds.contains?(42.6, -5.6) # => true
    # bounds.contains?(0.0, 0.0)   # => false
    # ```
    @[AlwaysInline]
    def contains?(lat : Float64, lon : Float64) : Bool
      lat >= @min_lat && lat <= @max_lat && lon >= @min_lon && lon <= @max_lon
    end

    # Returns the bounding box in `{min_lon, min_lat, max_lon, max_lat}` order
    # (OGC / GeoJSON bbox convention).
    #
    # ```
    # bounds = Geohash::Bounds.new(10.0, 20.0, 30.0, 40.0)
    # bounds.to_bbox # => {30.0, 10.0, 40.0, 20.0}
    # ```
    @[AlwaysInline]
    def to_bbox : {Float64, Float64, Float64, Float64}
      {@min_lon, @min_lat, @max_lon, @max_lat}
    end
  end

  # Standard Geohash Base32 alphabet (excludes `a`, `i`, `l`, `o`).
  BASE32 = "0123456789bcdefghjkmnpqrstuvwxyz"

  # Minimum supported Base32 encoding precision (characters).
  MIN_PRECISION = 1

  # Maximum supported Base32 encoding precision (characters, 60 bits).
  MAX_PRECISION = 12

  # The 8 compass neighbor directions in clockwise order starting at north.
  DIRECTIONS = {:n, :ne, :e, :se, :s, :sw, :w, :nw}

  private LAT_STEP_32     = 180.0 / 4294967296.0
  private LON_STEP_32     = 360.0 / 4294967296.0
  private INV_LAT_STEP_32 = 4294967296.0 / 180.0
  private INV_LON_STEP_32 = 4294967296.0 / 360.0
  private LAT_CENTER_BASE = -90.0 + 0.5 * LAT_STEP_32
  private LON_CENTER_BASE = -180.0 + 0.5 * LON_STEP_32

  private LON_MASK = 0xAAAA_AAAA_AAAA_AAAA_u64
  private LAT_MASK = 0x5555_5555_5555_5555_u64

  # Precomputed cell spans for precisions 0..12 stored in heap-backed Slices
  # (avoids StaticArray by-value stack copies on `.to_unsafe`).
  private LON_STEPS = Slice(Float64).new(13) do |p|
    total_bits = p * 5
    lon_bits = (total_bits + 1) >> 1
    360.0 / (1_u64 << lon_bits).to_f64
  end

  private LAT_STEPS = Slice(Float64).new(13) do |p|
    total_bits = p * 5
    lat_bits = total_bits >> 1
    180.0 / (1_u64 << lat_bits).to_f64
  end

  private LON_CENTER_BASES = Slice(Float64).new(13) do |p|
    -180.0 + 0.5 * LON_STEPS[p]
  end

  private LAT_CENTER_BASES = Slice(Float64).new(13) do |p|
    -90.0 + 0.5 * LAT_STEPS[p]
  end

  private DECODE_MAP = begin
    table = Slice(Int8).new(256, -1_i8)
    BASE32.each_byte.with_index do |b, idx|
      table[b] = idx.to_i8
      if b >= 'a'.ord.to_u8 && b <= 'z'.ord.to_u8
        table[b - 32_u8] = idx.to_i8
      end
    end
    table
  end

  # Pre-deinterleaved 5-bit Base32 lookup table: for each valid character with
  # 5-bit value (b4 b3 b2 b1 b0), stores ((b4 b2 b0) << 2) | (b3 b1) in bits 0..4,
  # and -1_i8 for invalid bytes. For even character indices, bits 4..2 are lon (3 bits)
  # and bits 1..0 are lat (2 bits); for odd indices, bits 4..2 are lat (3 bits)
  # and bits 1..0 are lon (2 bits). Eliminates compact_bits during Base32 decoding.
  private DECODE_SPLIT = begin
    table = Slice(Int8).new(256, -1_i8)
    BASE32.each_byte.with_index do |b, idx|
      hi3 = ((idx >> 2) & 4) | ((idx >> 1) & 2) | (idx & 1)
      lo2 = ((idx >> 2) & 2) | ((idx >> 1) & 1)
      packed = ((hi3 << 2) | lo2).to_i8
      table[b] = packed
      if b >= 'a'.ord.to_u8 && b <= 'z'.ord.to_u8
        table[b - 32_u8] = packed
      end
    end
    table
  end

  # Encodes `(lat, lon)` into a Base32 geohash string of length `precision`
  # (`1..12`, default `9`).
  #
  # Raises `Geohash::Error` if `precision` is outside `1..12`, or if `lat`/`lon`
  # are non-finite or outside `[-90, 90]` / `[-180, 180]`.
  #
  # ```
  # require "geohash"
  #
  # Geohash.encode(37.7749, -122.4194) # => "9q8yyk8yt"
  # Geohash.encode(42.6, -5.6, 5)      # => "ezs42"
  # Geohash.encode(0.0, 0.0, 9)        # => "s00000000"
  # ```
  def self.encode(lat : Float64, lon : Float64, precision : Int32 = 9) : String
    if precision < MIN_PRECISION || precision > MAX_PRECISION
      raise Error.new("Geohash precision must be between #{MIN_PRECISION} and #{MAX_PRECISION}, got #{precision}")
    end
    validate_coordinates(lat, lon)
    bits = interleave(quantize_lon(lon), quantize_lat(lat))
    encode_u64_to_base32(bits, precision)
  end

  # Encodes `(lat, lon)` into a 64-bit unsigned integer geohash with 32 bits of
  # longitude interleaved with 32 bits of latitude (MSB = longitude bit 31).
  #
  # The numeric ordering of the returned `UInt64` matches the lexicographic
  # ordering of Base32 geohashes, making it suitable for fast spatial sorting
  # and B-Tree indexing.
  #
  # Raises `Geohash::Error` if `lat`/`lon` are non-finite or outside
  # `[-90, 90]` / `[-180, 180]`.
  #
  # ```
  # Geohash.encode_u64(-90.0, -180.0) # => 0_u64
  # Geohash.encode_u64(0.0, 0.0)      # => 0xC000_0000_0000_0000_u64
  # Geohash.encode_u64(90.0, 180.0)   # => UInt64::MAX
  # ```
  def self.encode_u64(lat : Float64, lon : Float64) : UInt64
    validate_coordinates(lat, lon)
    lon_q = quantize_lon(lon)
    lat_q = quantize_lat(lat)
    interleave(lon_q, lat_q)
  end

  # Decodes a 64-bit integer geohash into its `Bounds` cell.
  #
  # ```
  # u64 = Geohash.encode_u64(37.7749, -122.4194)
  # bounds = Geohash.decode_u64_bounds(u64)
  # bounds.contains?(37.7749, -122.4194) # => true
  # ```
  def self.decode_u64_bounds(hash : UInt64) : Bounds
    lon_bits = compact_bits(hash >> 1)
    lat_bits = compact_bits(hash)

    min_lon = -180.0 + lon_bits.to_f64 * LON_STEP_32
    max_lon = min_lon + LON_STEP_32
    min_lat = -90.0 + lat_bits.to_f64 * LAT_STEP_32
    max_lat = min_lat + LAT_STEP_32

    Bounds.new(min_lat, max_lat, min_lon, max_lon)
  end

  # Decodes a 64-bit integer geohash into its center `{lat, lon}` coordinates.
  #
  # ```
  # u64 = Geohash.encode_u64(37.7749, -122.4194)
  # lat, lon = Geohash.decode_u64(u64)
  # (lat - 37.7749).abs < 1e-7   # => true
  # (lon - -122.4194).abs < 1e-7 # => true
  # ```
  def self.decode_u64(hash : UInt64) : {Float64, Float64}
    lon_bits = compact_bits(hash >> 1)
    lat_bits = compact_bits(hash)
    {
      LAT_CENTER_BASE + lat_bits.to_f64 * LAT_STEP_32,
      LON_CENTER_BASE + lon_bits.to_f64 * LON_STEP_32,
    }
  end

  # Decodes a Base32 geohash string (case-insensitive, arbitrary non-empty
  # length) into its `Bounds`.
  #
  # Raises `Geohash::Error` if `hash` is empty or contains invalid characters.
  #
  # ```
  # bounds = Geohash.decode_bounds("ezs42")
  # bounds.contains?(42.6, -5.6) # => true
  # ```
  def self.decode_bounds(hash : String) : Bounds
    len = hash.bytesize
    raise Error.new("Geohash cannot be empty") if len == 0

    if len <= MAX_PRECISION
      lon_idx, lat_idx = decode_base32_grid(hash, len)

      lon_step = LON_STEPS.to_unsafe[len]
      lat_step = LAT_STEPS.to_unsafe[len]

      min_lon = -180.0 + lon_idx.to_f64 * lon_step
      max_lon = min_lon + lon_step
      min_lat = -90.0 + lat_idx.to_f64 * lat_step
      max_lat = min_lat + lat_step

      Bounds.new(min_lat, max_lat, min_lon, max_lon)
    else
      decode_bounds_long(hash)
    end
  end

  # Decodes a Base32 geohash string (case-insensitive) into its bounding box
  # tuple `{min_lon, min_lat, max_lon, max_lat}` (OGC / GeoJSON bbox order).
  #
  # Raises `Geohash::Error` if `hash` is empty or contains invalid characters.
  #
  # ```
  # min_lon, min_lat, max_lon, max_lat = Geohash.decode_bbox("ezs42")
  # min_lon < -5.6 && -5.6 < max_lon # => true
  # ```
  def self.decode_bbox(hash : String) : {Float64, Float64, Float64, Float64}
    decode_bounds(hash).to_bbox
  end

  # Decodes a Base32 geohash string (case-insensitive) into its center
  # `{lat, lon}` coordinates.
  #
  # Raises `Geohash::Error` if `hash` is empty or contains invalid characters.
  #
  # ```
  # lat, lon = Geohash.decode("ezs42")
  # (lat - 42.6).abs < 0.03 # => true
  # (lon - -5.6).abs < 0.03 # => true
  # ```
  def self.decode(hash : String) : {Float64, Float64}
    len = hash.bytesize
    raise Error.new("Geohash cannot be empty") if len == 0

    if len <= MAX_PRECISION
      lon_idx, lat_idx = decode_base32_grid(hash, len)

      {
        LAT_CENTER_BASES.to_unsafe[len] + lat_idx.to_f64 * LAT_STEPS.to_unsafe[len],
        LON_CENTER_BASES.to_unsafe[len] + lon_idx.to_f64 * LON_STEPS.to_unsafe[len],
      }
    else
      decode_bounds_long(hash).center
    end
  end

  # Returns the adjacent geohash in `direction` (`:n`, `:ne`, `:e`, `:se`,
  # `:s`, `:sw`, `:w`, `:nw`). Input is case-insensitive and the returned
  # geohash is lowercase.
  #
  # Longitude wraps seamlessly across the antimeridian (±180°), and latitude
  # wraps modulo the cell grid height at the poles so every cell has a well-
  # defined neighbor in all 8 directions.
  #
  # Raises `Geohash::Error` if `hash` is empty/invalid or `direction` is unknown.
  #
  # ```
  # Geohash.neighbor("ezs42", :n) # => "ezs48"
  # Geohash.neighbor("ezs42", :w) # => "ezefr"
  # ```
  def self.neighbor(hash : String, direction : Symbol) : String
    len = hash.bytesize
    raise Error.new("Geohash cannot be empty") if len == 0
    dlat, dlon = direction_delta(direction)

    if len <= MAX_PRECISION
      bits = decode_base32_bits(hash)
      total_bits = len * 5
      aligned = bits << (64 - total_bits)

      lon_bit_count = (total_bits + 1) >> 1
      lat_bit_count = total_bits >> 1

      slon = aligned & LON_MASK
      slat = aligned & LAT_MASK

      if dlon != 0
        lon_step = 1_u64 << (65 - (lon_bit_count << 1))
        slon = dlon > 0 ? (((slon | LAT_MASK) &+ lon_step) & LON_MASK) : ((slon &- lon_step) & LON_MASK)
      end

      if dlat != 0
        lat_step = 1_u64 << (64 - (lat_bit_count << 1))
        slat = dlat > 0 ? (((slat | LON_MASK) &+ lat_step) & LAT_MASK) : ((slat &- lat_step) & LAT_MASK)
      end

      encode_u64_to_base32(slon | slat, len)
    else
      step_long_hash(hash, dlat, dlon)
    end
  end

  # Returns all 8 adjacent geohashes keyed by compass direction
  # (`:n`, `:ne`, `:e`, `:se`, `:s`, `:sw`, `:w`, `:nw`).
  #
  # Input is case-insensitive and returned geohashes are lowercase.
  # Raises `Geohash::Error` if `hash` is empty or contains invalid characters.
  #
  # ```
  # nb = Geohash.neighbors("ezs42")
  # nb[:n]  # => "ezs48"
  # nb[:ne] # => "ezs49"
  # nb[:e]  # => "ezs43"
  # nb[:w]  # => "ezefr"
  # ```
  def self.neighbors(hash : String) : Hash(Symbol, String)
    len = hash.bytesize
    raise Error.new("Geohash cannot be empty") if len == 0

    if len <= MAX_PRECISION
      bits = decode_base32_bits(hash)
      total_bits = len * 5
      aligned = bits << (64 - total_bits)

      lon_bit_count = (total_bits + 1) >> 1
      lat_bit_count = total_bits >> 1

      slon = aligned & LON_MASK
      slat = aligned & LAT_MASK
      lon_step = 1_u64 << (65 - (lon_bit_count << 1))
      lat_step = 1_u64 << (64 - (lat_bit_count << 1))

      slon_w = (slon &- lon_step) & LON_MASK
      slon_e = ((slon | LAT_MASK) &+ lon_step) & LON_MASK
      slat_s = (slat &- lat_step) & LAT_MASK
      slat_n = ((slat | LON_MASK) &+ lat_step) & LAT_MASK

      result = Hash(Symbol, String).new(initial_capacity: 8)
      result[:n] = encode_u64_to_base32(slon | slat_n, len)
      result[:ne] = encode_u64_to_base32(slon_e | slat_n, len)
      result[:e] = encode_u64_to_base32(slon_e | slat, len)
      result[:se] = encode_u64_to_base32(slon_e | slat_s, len)
      result[:s] = encode_u64_to_base32(slon | slat_s, len)
      result[:sw] = encode_u64_to_base32(slon_w | slat_s, len)
      result[:w] = encode_u64_to_base32(slon_w | slat, len)
      result[:nw] = encode_u64_to_base32(slon_w | slat_n, len)
      result
    else
      result = Hash(Symbol, String).new(initial_capacity: 8)
      DIRECTIONS.each do |dir|
        dlat, dlon = direction_delta(dir)
        result[dir] = step_long_hash(hash, dlat, dlon)
      end
      result
    end
  end

  @[AlwaysInline]
  private def self.validate_coordinates(lat : Float64, lon : Float64) : Nil
    # Range comparisons reject NaN and ±Infinity without extra finite? calls.
    unless (lat >= -90.0) & (lat <= 90.0) & (lon >= -180.0) & (lon <= 180.0)
      raise_invalid_coordinates(lat, lon)
    end
  end

  @[NoInline]
  private def self.raise_invalid_coordinates(lat : Float64, lon : Float64) : NoReturn
    unless lat.finite? && lat >= -90.0 && lat <= 90.0
      raise Error.new("Latitude #{lat} out of range [-90, 90]")
    end
    raise Error.new("Longitude #{lon} out of range [-180, 180]")
  end

  @[AlwaysInline]
  private def self.quantize_lat(lat : Float64) : UInt32
    raw = (lat + 90.0) * INV_LAT_STEP_32
    frac = raw - raw.trunc
    if (frac - 0.5).abs < 0.49999
      return raw.to_u32!
    end
    quantize_lat_exact(lat, raw)
  end

  @[NoInline]
  private def self.quantize_lat_exact(lat : Float64, raw : Float64) : UInt32
    q = raw >= 4294967296.0 ? UInt32::MAX : raw.to_u32!
    lo = -90.0 + q.to_f64 * LAT_STEP_32
    if lat < lo
      q &- 1_u32
    elsif q < UInt32::MAX && lat >= lo + LAT_STEP_32
      q &+ 1_u32
    else
      q
    end
  end

  @[AlwaysInline]
  private def self.quantize_lon(lon : Float64) : UInt32
    raw = (lon + 180.0) * INV_LON_STEP_32
    frac = raw - raw.trunc
    if (frac - 0.5).abs < 0.49999
      return raw.to_u32!
    end
    quantize_lon_exact(lon, raw)
  end

  @[NoInline]
  private def self.quantize_lon_exact(lon : Float64, raw : Float64) : UInt32
    q = raw >= 4294967296.0 ? UInt32::MAX : raw.to_u32!
    lo = -180.0 + q.to_f64 * LON_STEP_32
    if lon < lo
      q &- 1_u32
    elsif q < UInt32::MAX && lon >= lo + LON_STEP_32
      q &+ 1_u32
    else
      q
    end
  end

  # Spreads the 32 bits of `x` into even bit positions (0, 2, 4, ..., 62).
  @[AlwaysInline]
  private def self.spread_bits(x : UInt32) : UInt64
    v = x.to_u64
    v = (v | (v << 16)) & 0x0000_FFFF_0000_FFFF_u64
    v = (v | (v << 8)) & 0x00FF_00FF_00FF_00FF_u64
    v = (v | (v << 4)) & 0x0F0F_0F0F_0F0F_0F0F_u64
    v = (v | (v << 2)) & 0x3333_3333_3333_3333_u64
    (v | (v << 1)) & 0x5555_5555_5555_5555_u64
  end

  # Compacts even bit positions (0, 2, 4, ..., 62) into a 32-bit integer.
  @[AlwaysInline]
  private def self.compact_bits(v : UInt64) : UInt32
    x = v & 0x5555_5555_5555_5555_u64
    x = (x | (x >> 1)) & 0x3333_3333_3333_3333_u64
    x = (x | (x >> 2)) & 0x0F0F_0F0F_0F0F_0F0F_u64
    x = (x | (x >> 4)) & 0x00FF_00FF_00FF_00FF_u64
    x = (x | (x >> 8)) & 0x0000_FFFF_0000_FFFF_u64
    ((x | (x >> 16)) & 0x0000_0000_FFFF_FFFF_u64).to_u32!
  end

  @[AlwaysInline]
  private def self.interleave(lon_bits : UInt32, lat_bits : UInt32) : UInt64
    (spread_bits(lon_bits) << 1) | spread_bits(lat_bits)
  end

  @[AlwaysInline]
  private def self.encode_u64_to_base32(bits : UInt64, precision : Int32) : String
    alphabet = BASE32.to_unsafe
    String.new(precision) do |buf|
      if precision == 9
        buf[0] = alphabet[((bits >> 59) & 0x1F_u64).to_i32!]
        buf[1] = alphabet[((bits >> 54) & 0x1F_u64).to_i32!]
        buf[2] = alphabet[((bits >> 49) & 0x1F_u64).to_i32!]
        buf[3] = alphabet[((bits >> 44) & 0x1F_u64).to_i32!]
        buf[4] = alphabet[((bits >> 39) & 0x1F_u64).to_i32!]
        buf[5] = alphabet[((bits >> 34) & 0x1F_u64).to_i32!]
        buf[6] = alphabet[((bits >> 29) & 0x1F_u64).to_i32!]
        buf[7] = alphabet[((bits >> 24) & 0x1F_u64).to_i32!]
        buf[8] = alphabet[((bits >> 19) & 0x1F_u64).to_i32!]
      else
        shift = 59
        i = 0
        while i < precision
          buf[i] = alphabet[((bits >> shift) & 0x1F_u64).to_i32!]
          shift -= 5
          i += 1
        end
      end
      {precision, precision}
    end
  end

  @[AlwaysInline]
  private def self.decode_base32_grid(hash : String, len : Int32) : {UInt32, UInt32}
    table = DECODE_SPLIT.to_unsafe
    ptr = hash.to_unsafe
    if len == 9
      d0 = table[ptr[0]]
      d1 = table[ptr[1]]
      d2 = table[ptr[2]]
      d3 = table[ptr[3]]
      d4 = table[ptr[4]]
      d5 = table[ptr[5]]
      d6 = table[ptr[6]]
      d7 = table[ptr[7]]
      d8 = table[ptr[8]]
      err = d0 | d1 | d2 | d3 | d4 | d5 | d6 | d7 | d8
      raise_invalid_char(hash) if err < 0_i8

      u0 = d0.to_u32!; u1 = d1.to_u32!; u2 = d2.to_u32!
      u3 = d3.to_u32!; u4 = d4.to_u32!; u5 = d5.to_u32!
      u6 = d6.to_u32!; u7 = d7.to_u32!; u8 = d8.to_u32!

      lon_idx = ((u0 >> 2) << 20) | ((u1 & 3_u32) << 18) |
                ((u2 >> 2) << 15) | ((u3 & 3_u32) << 13) |
                ((u4 >> 2) << 10) | ((u5 & 3_u32) << 8) |
                ((u6 >> 2) << 5) | ((u7 & 3_u32) << 3) |
                (u8 >> 2)
      lat_idx = ((u0 & 3_u32) << 20) | ((u1 >> 2) << 17) |
                ((u2 & 3_u32) << 15) | ((u3 >> 2) << 12) |
                ((u4 & 3_u32) << 10) | ((u5 >> 2) << 7) |
                ((u6 & 3_u32) << 5) | ((u7 >> 2) << 2) |
                (u8 & 3_u32)
      return {lon_idx, lat_idx}
    end

    lon_idx = 0_u32
    lat_idx = 0_u32
    err = 0_i8
    i = 0
    while i + 1 < len
      de = table[ptr[i]]
      do_ = table[ptr[i + 1]]
      err |= de | do_
      ue = de.to_u32!
      uo = do_.to_u32!
      lon_idx = (lon_idx << 5) | ((ue >> 2) << 2) | (uo & 3_u32)
      lat_idx = (lat_idx << 5) | ((ue & 3_u32) << 3) | (uo >> 2)
      i += 2
    end
    if i < len
      de = table[ptr[i]]
      err |= de
      ue = de.to_u32!
      lon_idx = (lon_idx << 3) | (ue >> 2)
      lat_idx = (lat_idx << 2) | (ue & 3_u32)
    end
    raise_invalid_char(hash) if err < 0_i8
    {lon_idx, lat_idx}
  end

  @[AlwaysInline]
  private def self.decode_base32_bits(hash : String) : UInt64
    table = DECODE_MAP.to_unsafe
    ptr = hash.to_unsafe
    len = hash.bytesize
    if len == 9
      v0 = table[ptr[0]]
      v1 = table[ptr[1]]
      v2 = table[ptr[2]]
      v3 = table[ptr[3]]
      v4 = table[ptr[4]]
      v5 = table[ptr[5]]
      v6 = table[ptr[6]]
      v7 = table[ptr[7]]
      v8 = table[ptr[8]]
      err = v0 | v1 | v2 | v3 | v4 | v5 | v6 | v7 | v8
      raise_invalid_char(hash) if err < 0_i8
      return (v0.to_u64 << 40) | (v1.to_u64 << 35) | (v2.to_u64 << 30) |
        (v3.to_u64 << 25) | (v4.to_u64 << 20) | (v5.to_u64 << 15) |
        (v6.to_u64 << 10) | (v7.to_u64 << 5) | v8.to_u64
    end

    bits = 0_u64
    err = 0_i8
    i = 0
    while i < len
      val = table[ptr[i]]
      err |= val
      bits = (bits << 5) | val.to_u8!.to_u64
      i += 1
    end
    raise_invalid_char(hash) if err < 0_i8
    bits
  end

  @[NoInline]
  private def self.raise_invalid_char(hash : String) : NoReturn
    table = DECODE_MAP.to_unsafe
    hash.each_byte do |byte|
      if table[byte] < 0_i8
        raise Error.new("Invalid geohash character: #{byte.chr.inspect}")
      end
    end
    raise Error.new("Invalid geohash character")
  end

  private def self.decode_bounds_long(hash : String) : Bounds
    min_lat = -90.0
    max_lat = 90.0
    min_lon = -180.0
    max_lon = 180.0
    is_lon = true

    hash.each_byte do |byte|
      val = DECODE_MAP[byte]
      raise Error.new("Invalid geohash character: #{byte.chr.inspect}") if val < 0

      4.downto(0) do |shift|
        bit_set = ((val >> shift) & 1) == 1
        if is_lon
          mid = (min_lon + max_lon) * 0.5
          if bit_set
            min_lon = mid
          else
            max_lon = mid
          end
        else
          mid = (min_lat + max_lat) * 0.5
          if bit_set
            min_lat = mid
          else
            max_lat = mid
          end
        end
        is_lon = !is_lon
      end
    end

    Bounds.new(min_lat, max_lat, min_lon, max_lon)
  end

  @[AlwaysInline]
  private def self.direction_delta(direction : Symbol) : {Int32, Int32}
    case direction
    when :n  then {1, 0}
    when :ne then {1, 1}
    when :e  then {0, 1}
    when :se then {-1, 1}
    when :s  then {-1, 0}
    when :sw then {-1, -1}
    when :w  then {0, -1}
    when :nw then {1, -1}
    else
      raise Error.new("Invalid direction #{direction.inspect}; expected one of :n, :ne, :e, :se, :s, :sw, :w, :nw")
    end
  end

  private def self.step_long_hash(hash : String, dlat : Int32, dlon : Int32) : String
    len = hash.bytesize
    vals = Slice(Int32).new(len)
    hash.each_byte.with_index do |byte, i|
      val = DECODE_MAP[byte]
      raise Error.new("Invalid geohash character: #{byte.chr.inspect}") if val < 0
      vals[i] = val.to_i32
    end

    carry_lat = dlat
    carry_lon = dlon

    (len - 1).downto(0) do |i|
      break if carry_lat == 0 && carry_lon == 0

      v = vals[i]
      if i.even?
        # 3 lon bits (positions 4, 2, 0), 2 lat bits (positions 3, 1)
        lon_part = ((v >> 2) & 4) | ((v >> 1) & 2) | (v & 1)
        lat_part = ((v >> 2) & 2) | ((v >> 1) & 1)

        lon_sum = lon_part + carry_lon
        if lon_sum < 0
          lon_part = lon_sum + 8
          carry_lon = -1
        elsif lon_sum >= 8
          lon_part = lon_sum - 8
          carry_lon = 1
        else
          lon_part = lon_sum
          carry_lon = 0
        end

        lat_sum = lat_part + carry_lat
        if lat_sum < 0
          lat_part = lat_sum + 4
          carry_lat = -1
        elsif lat_sum >= 4
          lat_part = lat_sum - 4
          carry_lat = 1
        else
          lat_part = lat_sum
          carry_lat = 0
        end

        vals[i] = ((lon_part & 4) << 2) | ((lat_part & 2) << 2) |
                  ((lon_part & 2) << 1) | ((lat_part & 1) << 1) |
                  (lon_part & 1)
      else
        # 3 lat bits (positions 4, 2, 0), 2 lon bits (positions 3, 1)
        lat_part = ((v >> 2) & 4) | ((v >> 1) & 2) | (v & 1)
        lon_part = ((v >> 2) & 2) | ((v >> 1) & 1)

        lon_sum = lon_part + carry_lon
        if lon_sum < 0
          lon_part = lon_sum + 4
          carry_lon = -1
        elsif lon_sum >= 4
          lon_part = lon_sum - 4
          carry_lon = 1
        else
          lon_part = lon_sum
          carry_lon = 0
        end

        lat_sum = lat_part + carry_lat
        if lat_sum < 0
          lat_part = lat_sum + 8
          carry_lat = -1
        elsif lat_sum >= 8
          lat_part = lat_sum - 8
          carry_lat = 1
        else
          lat_part = lat_sum
          carry_lat = 0
        end

        vals[i] = ((lat_part & 4) << 2) | ((lon_part & 2) << 2) |
                  ((lat_part & 2) << 1) | ((lon_part & 1) << 1) |
                  (lat_part & 1)
      end
    end

    alphabet = BASE32.to_unsafe
    String.new(len) do |buf|
      len.times { |i| buf[i] = alphabet[vals[i]] }
      {len, len}
    end
  end
end
