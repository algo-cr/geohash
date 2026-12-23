module Geohash
  # Raised when invalid coordinates, precision, geohash strings, or directions
  # are passed to `Geohash` operations.
  class Error < Exception
  end

  # Geographic bounding box of a decoded geohash cell.
  struct Bounds
    getter min_lat : Float64
    getter max_lat : Float64
    getter min_lon : Float64
    getter max_lon : Float64

    def initialize(
      @min_lat : Float64,
      @max_lat : Float64,
      @min_lon : Float64,
      @max_lon : Float64,
    )
    end

    # Returns the center `{lat, lon}` of this bounding box.
    @[AlwaysInline]
    def center : {Float64, Float64}
      {(@min_lat + @max_lat) * 0.5, (@min_lon + @max_lon) * 0.5}
    end

    # Returns half the latitude span of this cell (`±lat_error` from `center`).
    @[AlwaysInline]
    def lat_error : Float64
      (@max_lat - @min_lat) * 0.5
    end

    # Returns half the longitude span of this cell (`±lon_error` from `center`).
    @[AlwaysInline]
    def lon_error : Float64
      (@max_lon - @min_lon) * 0.5
    end

    # Returns `true` if `(lat, lon)` lies within or on the boundary of this cell.
    @[AlwaysInline]
    def contains?(lat : Float64, lon : Float64) : Bool
      lat >= @min_lat && lat <= @max_lat && lon >= @min_lon && lon <= @max_lon
    end

    # Returns the bounding box in `{min_lon, min_lat, max_lon, max_lat}` order.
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

  private DECODE_MAP = begin
    table = StaticArray(Int8, 256).new(-1_i8)
    BASE32.each_byte.with_index do |b, idx|
      table[b] = idx.to_i8
      if b >= 'a'.ord.to_u8 && b <= 'z'.ord.to_u8
        table[b - 32_u8] = idx.to_i8
      end
    end
    table
  end

  # Encodes `(lat, lon)` into a Base32 geohash string of length `precision`
  # (`1..12`, default `9`).
  #
  # Raises `Geohash::Error` if `precision` is outside `1..12`, or if `lat`/`lon`
  # are non-finite or outside `[-90, 90]` / `[-180, 180]`.
  def self.encode(lat : Float64, lon : Float64, precision : Int32 = 9) : String
    if precision < MIN_PRECISION || precision > MAX_PRECISION
      raise Error.new("Geohash precision must be between #{MIN_PRECISION} and #{MAX_PRECISION}, got #{precision}")
    end
    bits = encode_u64(lat, lon)
    encode_u64_to_base32(bits, precision)
  end

  # Encodes `(lat, lon)` into a 64-bit unsigned integer geohash with 32 bits of
  # longitude interleaved with 32 bits of latitude (MSB = longitude bit 31).
  #
  # The numeric ordering of the returned `UInt64` matches the lexicographic
  # ordering of Base32 geohashes, making it suitable for fast spatial sorting
  # and indexing.
  #
  # Raises `Geohash::Error` if `lat`/`lon` are non-finite or outside
  # `[-90, 90]` / `[-180, 180]`.
  def self.encode_u64(lat : Float64, lon : Float64) : UInt64
    validate_coordinates(lat, lon)
    lon_q = quantize_lon(lon)
    lat_q = quantize_lat(lat)
    interleave(lon_q, lat_q)
  end

  # Decodes a 64-bit integer geohash into its bounding box.
  def self.decode_u64_bounds(hash : UInt64) : Bounds
    lon_bits = compact_bits(hash >> 1)
    lat_bits = compact_bits(hash)

    min_lon = -180.0 + lon_bits.to_f64 * LON_STEP_32
    max_lon = -180.0 + (lon_bits.to_u64 + 1_u64).to_f64 * LON_STEP_32
    min_lat = -90.0 + lat_bits.to_f64 * LAT_STEP_32
    max_lat = -90.0 + (lat_bits.to_u64 + 1_u64).to_f64 * LAT_STEP_32

    Bounds.new(min_lat, max_lat, min_lon, max_lon)
  end

  # Decodes a 64-bit integer geohash into its center `{lat, lon}` coordinates.
  def self.decode_u64(hash : UInt64) : {Float64, Float64}
    decode_u64_bounds(hash).center
  end

  # Decodes a Base32 geohash string (case-insensitive) into its `Bounds`.
  #
  # Raises `Geohash::Error` if `hash` is empty or contains invalid characters.
  def self.decode_bounds(hash : String) : Bounds
    raise Error.new("Geohash cannot be empty") if hash.empty?

    len = hash.bytesize
    if len <= MAX_PRECISION
      bits = decode_base32_bits(hash)
      total_bits = len * 5
      aligned = bits << (64 - total_bits)

      lon_bit_count = (total_bits + 1) >> 1
      lat_bit_count = total_bits >> 1

      lon_idx = compact_bits(aligned >> 1) >> (32 - lon_bit_count)
      lat_idx = compact_bits(aligned) >> (32 - lat_bit_count)

      lon_step = 360.0 / (1_u64 << lon_bit_count).to_f64
      lat_step = 180.0 / (1_u64 << lat_bit_count).to_f64

      min_lon = -180.0 + lon_idx.to_f64 * lon_step
      max_lon = -180.0 + (lon_idx.to_u64 + 1_u64).to_f64 * lon_step
      min_lat = -90.0 + lat_idx.to_f64 * lat_step
      max_lat = -90.0 + (lat_idx.to_u64 + 1_u64).to_f64 * lat_step

      Bounds.new(min_lat, max_lat, min_lon, max_lon)
    else
      decode_bounds_long(hash)
    end
  end

  # Decodes a Base32 geohash string into its bounding box tuple
  # `{min_lon, min_lat, max_lon, max_lat}` (OGC / GeoJSON bbox order).
  def self.decode_bbox(hash : String) : {Float64, Float64, Float64, Float64}
    decode_bounds(hash).to_bbox
  end

  # Decodes a Base32 geohash string into its center `{lat, lon}` coordinates.
  def self.decode(hash : String) : {Float64, Float64}
    decode_bounds(hash).center
  end

  # Returns the adjacent geohash in `direction` (`:n`, `:ne`, `:e`, `:se`,
  # `:s`, `:sw`, `:w`, `:nw`).
  #
  # Longitude wraps seamlessly across the antimeridian (±180°), and latitude
  # wraps modulo the cell grid height at the poles so every cell has a well-
  # defined neighbor in all 8 directions.
  #
  # Raises `Geohash::Error` if `hash` is empty/invalid or `direction` is unknown.
  def self.neighbor(hash : String, direction : Symbol) : String
    raise Error.new("Geohash cannot be empty") if hash.empty?
    dlat, dlon = direction_delta(direction)

    len = hash.bytesize
    if len <= MAX_PRECISION
      bits = decode_base32_bits(hash)
      total_bits = len * 5
      aligned = bits << (64 - total_bits)

      lon_bit_count = (total_bits + 1) >> 1
      lat_bit_count = total_bits >> 1

      lon_mask = (1_u32 << lon_bit_count) - 1_u32
      lat_mask = (1_u32 << lat_bit_count) - 1_u32

      lon_idx = compact_bits(aligned >> 1) >> (32 - lon_bit_count)
      lat_idx = compact_bits(aligned) >> (32 - lat_bit_count)

      encode_grid_cell(
        step_masked(lon_idx, dlon, lon_mask),
        step_masked(lat_idx, dlat, lat_mask),
        lon_bit_count,
        lat_bit_count,
        len,
      )
    else
      step_long_hash(hash, dlat, dlon)
    end
  end

  # Returns all 8 adjacent geohashes keyed by compass direction
  # (`:n`, `:ne`, `:e`, `:se`, `:s`, `:sw`, `:w`, `:nw`).
  #
  # Raises `Geohash::Error` if `hash` is empty or contains invalid characters.
  def self.neighbors(hash : String) : Hash(Symbol, String)
    raise Error.new("Geohash cannot be empty") if hash.empty?

    len = hash.bytesize
    if len <= MAX_PRECISION
      bits = decode_base32_bits(hash)
      total_bits = len * 5
      aligned = bits << (64 - total_bits)

      lon_bit_count = (total_bits + 1) >> 1
      lat_bit_count = total_bits >> 1

      lon_mask = (1_u32 << lon_bit_count) - 1_u32
      lat_mask = (1_u32 << lat_bit_count) - 1_u32

      lon_idx = compact_bits(aligned >> 1) >> (32 - lon_bit_count)
      lat_idx = compact_bits(aligned) >> (32 - lat_bit_count)

      lon_w = (lon_idx &- 1_u32) & lon_mask
      lon_e = (lon_idx &+ 1_u32) & lon_mask
      lat_s = (lat_idx &- 1_u32) & lat_mask
      lat_n = (lat_idx &+ 1_u32) & lat_mask

      result = Hash(Symbol, String).new(initial_capacity: 8)
      result[:n] = encode_grid_cell(lon_idx, lat_n, lon_bit_count, lat_bit_count, len)
      result[:ne] = encode_grid_cell(lon_e, lat_n, lon_bit_count, lat_bit_count, len)
      result[:e] = encode_grid_cell(lon_e, lat_idx, lon_bit_count, lat_bit_count, len)
      result[:se] = encode_grid_cell(lon_e, lat_s, lon_bit_count, lat_bit_count, len)
      result[:s] = encode_grid_cell(lon_idx, lat_s, lon_bit_count, lat_bit_count, len)
      result[:sw] = encode_grid_cell(lon_w, lat_s, lon_bit_count, lat_bit_count, len)
      result[:w] = encode_grid_cell(lon_w, lat_idx, lon_bit_count, lat_bit_count, len)
      result[:nw] = encode_grid_cell(lon_w, lat_n, lon_bit_count, lat_bit_count, len)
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
    unless lat.finite? && lat >= -90.0 && lat <= 90.0
      raise Error.new("Latitude #{lat} out of range [-90, 90]")
    end
    unless lon.finite? && lon >= -180.0 && lon <= 180.0
      raise Error.new("Longitude #{lon} out of range [-180, 180]")
    end
  end

  @[AlwaysInline]
  private def self.quantize_lat(lat : Float64) : UInt32
    raw = (lat + 90.0) * INV_LAT_STEP_32
    q = raw >= 4294967296.0 ? UInt32::MAX : raw.to_u32
    if q > 0_u32 && lat < -90.0 + q.to_f64 * LAT_STEP_32
      q -= 1_u32
    elsif q < UInt32::MAX && lat >= -90.0 + (q.to_u64 + 1_u64).to_f64 * LAT_STEP_32
      q += 1_u32
    end
    q
  end

  @[AlwaysInline]
  private def self.quantize_lon(lon : Float64) : UInt32
    raw = (lon + 180.0) * INV_LON_STEP_32
    q = raw >= 4294967296.0 ? UInt32::MAX : raw.to_u32
    if q > 0_u32 && lon < -180.0 + q.to_f64 * LON_STEP_32
      q -= 1_u32
    elsif q < UInt32::MAX && lon >= -180.0 + (q.to_u64 + 1_u64).to_f64 * LON_STEP_32
      q += 1_u32
    end
    q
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
    ((x | (x >> 16)) & 0x0000_0000_FFFF_FFFF_u64).to_u32
  end

  @[AlwaysInline]
  private def self.interleave(lon_bits : UInt32, lat_bits : UInt32) : UInt64
    (spread_bits(lon_bits) << 1) | spread_bits(lat_bits)
  end

  @[AlwaysInline]
  private def self.encode_u64_to_base32(bits : UInt64, precision : Int32) : String
    alphabet = BASE32.to_unsafe
    String.new(precision) do |buf|
      shift = 59
      i = 0
      while i < precision
        buf[i] = alphabet[((bits >> shift) & 0x1F_u64).to_i32]
        shift -= 5
        i += 1
      end
      {precision, precision}
    end
  end

  @[AlwaysInline]
  private def self.encode_grid_cell(
    lon_idx : UInt32,
    lat_idx : UInt32,
    lon_bit_count : Int32,
    lat_bit_count : Int32,
    precision : Int32,
  ) : String
    aligned = interleave(lon_idx << (32 - lon_bit_count), lat_idx << (32 - lat_bit_count))
    encode_u64_to_base32(aligned, precision)
  end

  @[AlwaysInline]
  private def self.decode_base32_bits(hash : String) : UInt64
    bits = 0_u64
    table = DECODE_MAP.to_unsafe
    ptr = hash.to_unsafe
    len = hash.bytesize
    i = 0
    while i < len
      byte = ptr[i]
      val = table[byte]
      raise Error.new("Invalid geohash character: #{byte.chr.inspect}") if val < 0
      bits = (bits << 5) | val.to_u64
      i += 1
    end
    bits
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
  private def self.step_masked(idx : UInt32, delta : Int32, mask : UInt32) : UInt32
    if delta > 0
      (idx &+ 1_u32) & mask
    elsif delta < 0
      (idx &- 1_u32) & mask
    else
      idx
    end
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
