require "./spec_helper"

# Reference iterative bisection implementation used to cross-check our fast
# Morton-based encoder bit-for-bit across random and boundary coordinates.
private def reference_encode(lat : Float64, lon : Float64, precision : Int32) : String
  min_lat = -90.0
  max_lat = 90.0
  min_lon = -180.0
  max_lon = 180.0
  is_lon = true
  bit = 0
  ch = 0

  String.build(precision) do |io|
    count = 0
    while count < precision
      if is_lon
        mid = (min_lon + max_lon) * 0.5
        if lon >= mid
          ch = (ch << 1) | 1
          min_lon = mid
        else
          ch <<= 1
          max_lon = mid
        end
      else
        mid = (min_lat + max_lat) * 0.5
        if lat >= mid
          ch = (ch << 1) | 1
          min_lat = mid
        else
          ch <<= 1
          max_lat = mid
        end
      end

      is_lon = !is_lon
      bit += 1
      if bit == 5
        io.write_byte(Geohash::BASE32.byte_at(ch))
        bit = 0
        ch = 0
        count += 1
      end
    end
  end
end

describe Geohash do
  describe ".encode and .decode" do
    it "matches canonical geohash test vectors" do
      # Classic Wikipedia / Gustavo Niemeyer test vectors
      Geohash.encode(42.6, -5.6, 5).should eq("ezs42")
      Geohash.encode(57.64911, 10.40744, 11).should eq("u4pruydqqvj")
      Geohash.encode(40.7128, -74.0060, 7).should eq("dr5regw")

      # San Francisco, London, Tokyo
      Geohash.encode(37.7749, -122.4194, 9).should eq("9q8yyk8yt")
      Geohash.encode(51.5074, -0.1278, 9).should eq("gcpvj0duq")
      Geohash.encode(35.6762, 139.6503, 9).should eq("xn76cydhz")

      # Equator & Prime Meridian
      Geohash.encode(0.0, 0.0, 9).should eq("s00000000")
      Geohash.encode(-0.0, -0.0, 9).should eq("s00000000")

      # Poles and Antimeridian corners
      Geohash.encode(90.0, 180.0, 9).should eq("zzzzzzzzz")
      Geohash.encode(-90.0, -180.0, 9).should eq("000000000")
      Geohash.encode(90.0, -180.0, 9).should eq("bpbpbpbpb")
      Geohash.encode(-90.0, 180.0, 9).should eq("pbpbpbpbp")
      Geohash.encode(90.0, 0.0, 9).should eq("upbpbpbpb")
      Geohash.encode(-90.0, 0.0, 9).should eq("h00000000")
      Geohash.encode(0.0, 180.0, 9).should eq("xbpbpbpbp")
      Geohash.encode(0.0, -180.0, 9).should eq("800000000")
    end

    it "defaults to precision 9" do
      hash = Geohash.encode(37.7749, -122.4194)
      hash.size.should eq(9)
      hash.should eq("9q8yyk8yt")
    end

    it "decodes case-insensitively" do
      Geohash.decode("EZS42").should eq(Geohash.decode("ezs42"))
      Geohash.decode_bounds("U4PRUYDQQVJ").should eq(Geohash.decode_bounds("u4pruydqqvj"))
      Geohash.decode_bbox("9Q8YYK8YT").should eq(Geohash.decode_bbox("9q8yyk8yt"))
    end

    it "round-trips within exact error bounds for all precisions 1..12" do
      coords = [
        {37.7749, -122.4194},  # San Francisco
        {51.5074, -0.1278},    # London
        {35.6762, 139.6503},   # Tokyo
        {40.7128, -74.0060},   # New York
        {-33.8688, 151.2093},  # Sydney
        {0.0, 0.0},            # Equator / Prime Meridian
        {90.0, 0.0},           # North Pole
        {-90.0, 0.0},          # South Pole
        {0.0, 180.0},          # Antimeridian +180
        {0.0, -180.0},         # Antimeridian -180
        {90.0, 180.0},         # NE corner
        {-90.0, -180.0},       # SW corner
        {-1e-12, -1e-12},      # Just SW of origin
        {1e-12, -179.9999999}, # Just east of -180
        {-1e-12, 179.9999999}, # Just west of +180
      ]

      coords.each do |lat, lon|
        (Geohash::MIN_PRECISION..Geohash::MAX_PRECISION).each do |precision|
          hash = Geohash.encode(lat, lon, precision)
          hash.size.should eq(precision)

          # Exact parity with reference bisection
          hash.should eq(reference_encode(lat, lon, precision))

          bounds = Geohash.decode_bounds(hash)
          bounds.contains?(lat, lon).should be_true

          total_bits = precision * 5
          lon_bits = (total_bits + 1) // 2
          lat_bits = total_bits // 2
          expected_lat_err = 90.0 / (1_u64 << lat_bits).to_f64
          expected_lon_err = 180.0 / (1_u64 << lon_bits).to_f64

          bounds.lat_error.should be_close(expected_lat_err, 1e-15)
          bounds.lon_error.should be_close(expected_lon_err, 1e-15)

          dlat, dlon = Geohash.decode(hash)
          {dlat, dlon}.should eq(bounds.center)
          (dlat - lat).abs.should be <= bounds.lat_error + 1e-15
          (dlon - lon).abs.should be <= bounds.lon_error + 1e-15

          # decode_bbox returns {min_lon, min_lat, max_lon, max_lat}
          bbox = Geohash.decode_bbox(hash)
          bbox.should eq({bounds.min_lon, bounds.min_lat, bounds.max_lon, bounds.max_lat})
          bbox.should eq(bounds.to_bbox)
        end
      end
    end

    it "matches reference bisection on 500 random coordinates and near-boundary values" do
      rng = Random::PCG32.new(2026_u64)
      500.times do
        lat = rng.next_float * 180.0 - 90.0
        lon = rng.next_float * 360.0 - 180.0
        Geohash.encode(lat, lon, 12).should eq(reference_encode(lat, lon, 12))
      end

      # Sub-ULP values near dyadic boundaries
      [-1e-300, 1e-300, -45.0, 45.0, -90.0 + 1e-15, 90.0 - 1e-15].each do |lat|
        [-1e-300, 1e-300, -90.0, 90.0, -180.0 + 1e-15, 180.0 - 1e-15].each do |lon|
          Geohash.encode(lat, lon, 12).should eq(reference_encode(lat, lon, 12))
        end
      end
    end

    it "supports decoding hashes longer than 12 characters" do
      long_hash = "u4pruydqqvj8b"
      bounds = Geohash.decode_bounds(long_hash)
      parent_bounds = Geohash.decode_bounds("u4pruydqqvj")
      bounds.min_lat.should be >= parent_bounds.min_lat
      bounds.max_lat.should be <= parent_bounds.max_lat
      bounds.min_lon.should be >= parent_bounds.min_lon
      bounds.max_lon.should be <= parent_bounds.max_lon

      lat, lon = Geohash.decode(long_hash)
      bounds.contains?(lat, lon).should be_true
    end
  end

  describe ".neighbor and .neighbors" do
    it "matches canonical neighbors for ezs42" do
      nb = Geohash.neighbors("ezs42")
      nb.size.should eq(8)
      nb[:n].should eq("ezs48")
      nb[:ne].should eq("ezs49")
      nb[:e].should eq("ezs43")
      nb[:se].should eq("ezs41")
      nb[:s].should eq("ezs40")
      nb[:sw].should eq("ezefp")
      nb[:w].should eq("ezefr")
      nb[:nw].should eq("ezefx")

      Geohash::DIRECTIONS.each do |dir|
        Geohash.neighbor("ezs42", dir).should eq(nb[dir])
      end
    end

    it "handles case-insensitive input and returns lowercase canonical hashes" do
      Geohash.neighbor("EZS42", :w).should eq("ezefr")
      Geohash.neighbors("EZS42").should eq(Geohash.neighbors("ezs42"))
    end

    it "satisfies adjacency, symmetry, and diagonal composition invariants across precisions 1..12" do
      opposites = {
        :n  => :s,
        :s  => :n,
        :e  => :w,
        :w  => :e,
        :ne => :sw,
        :sw => :ne,
        :nw => :se,
        :se => :nw,
      }

      cities = [
        {37.7749, -122.4194}, # San Francisco
        {51.5074, -0.1278},   # London
        {35.6762, 139.6503},  # Tokyo
        {0.0, 0.0},           # Equator / Prime Meridian
      ]

      cities.each do |lat, lon|
        (1..12).each do |precision|
          h = Geohash.encode(lat, lon, precision)
          nb = Geohash.neighbors(h)
          b = Geohash.decode_bounds(h)

          # All 8 neighbors are distinct and have the same length (for precision >= 1,
          # grid is at least 8x4 so all 8 neighbors are distinct)
          nb.values.uniq.size.should eq(8)
          nb.each_value { |nh| nh.size.should eq(precision) }

          # Reverse symmetry
          opposites.each do |dir, opp|
            Geohash.neighbor(nb[dir], opp).should eq(h)
            Geohash.neighbor(h, dir).should eq(nb[dir])
          end

          # Diagonal composition
          Geohash.neighbor(nb[:n], :e).should eq(nb[:ne])
          Geohash.neighbor(nb[:e], :n).should eq(nb[:ne])
          Geohash.neighbor(nb[:s], :e).should eq(nb[:se])
          Geohash.neighbor(nb[:s], :w).should eq(nb[:sw])
          Geohash.neighbor(nb[:n], :w).should eq(nb[:nw])

          # Geometric edge-touching invariants (interior cells away from ±90/±180)
          if b.max_lat < 90.0 && b.min_lat > -90.0 && b.max_lon < 180.0 && b.min_lon > -180.0
            bn = Geohash.decode_bounds(nb[:n])
            bs = Geohash.decode_bounds(nb[:s])
            be = Geohash.decode_bounds(nb[:e])
            bw = Geohash.decode_bounds(nb[:w])
            bne = Geohash.decode_bounds(nb[:ne])
            bsw = Geohash.decode_bounds(nb[:sw])

            bn.min_lat.should be_close(b.max_lat, 1e-12)
            bn.min_lon.should be_close(b.min_lon, 1e-12)
            bn.max_lon.should be_close(b.max_lon, 1e-12)

            bs.max_lat.should be_close(b.min_lat, 1e-12)
            bs.min_lon.should be_close(b.min_lon, 1e-12)

            be.min_lon.should be_close(b.max_lon, 1e-12)
            be.min_lat.should be_close(b.min_lat, 1e-12)

            bw.max_lon.should be_close(b.min_lon, 1e-12)
            bw.min_lat.should be_close(b.min_lat, 1e-12)

            bne.min_lat.should be_close(b.max_lat, 1e-12)
            bne.min_lon.should be_close(b.max_lon, 1e-12)

            bsw.max_lat.should be_close(b.min_lat, 1e-12)
            bsw.max_lon.should be_close(b.min_lon, 1e-12)
          end
        end
      end
    end

    it "wraps cleanly across the antimeridian (±180°) and poles (±90°)" do
      east_edge = Geohash.encode(0.0, 179.999999, 6)
      wrapped_e = Geohash.neighbor(east_edge, :e)
      Geohash.decode_bounds(wrapped_e).min_lon.should eq(-180.0)
      Geohash.neighbor(wrapped_e, :w).should eq(east_edge)

      west_edge = Geohash.encode(0.0, -179.999999, 6)
      wrapped_w = Geohash.neighbor(west_edge, :w)
      Geohash.decode_bounds(wrapped_w).max_lon.should eq(180.0)
      Geohash.neighbor(wrapped_w, :e).should eq(west_edge)

      # North/South pole wrap symmetry
      np = Geohash.encode(90.0, 0.0, 5)
      np_n = Geohash.neighbor(np, :n)
      Geohash.decode_bounds(np_n).min_lat.should eq(-90.0)
      Geohash.neighbor(np_n, :s).should eq(np)

      sp = Geohash.encode(-90.0, 0.0, 5)
      sp_s = Geohash.neighbor(sp, :s)
      Geohash.decode_bounds(sp_s).max_lat.should eq(90.0)
      Geohash.neighbor(sp_s, :n).should eq(sp)
    end

    it "supports neighbors for hashes longer than 12 characters" do
      long_hash = "9q8yyk8yu4p2z"
      nb = Geohash.neighbors(long_hash)
      nb.size.should eq(8)
      Geohash.neighbor(nb[:n], :s).should eq(long_hash)
      Geohash.neighbor(nb[:e], :w).should eq(long_hash)
      Geohash.neighbor(nb[:ne], :sw).should eq(long_hash)
      Geohash.neighbor(nb[:nw], :se).should eq(long_hash)
      Geohash.neighbor(nb[:n], :e).should eq(nb[:ne])

      b = Geohash.decode_bounds(long_hash)
      Geohash.decode_bounds(nb[:n]).min_lat.should be_close(b.max_lat, 1e-12)
      Geohash.decode_bounds(nb[:e]).min_lon.should be_close(b.max_lon, 1e-12)
    end
  end

  describe ".encode_u64 and .decode_u64" do
    it "encodes extreme and origin coordinates to exact bit patterns" do
      Geohash.encode_u64(-90.0, -180.0).should eq(0_u64)
      Geohash.encode_u64(90.0, 180.0).should eq(UInt64::MAX)
      # (0.0, 0.0) => lon MSB = 1 (bit 63), lat MSB = 1 (bit 62), all lower bits 0
      Geohash.encode_u64(0.0, 0.0).should eq(0xC000_0000_0000_0000_u64)
    end

    it "round-trips with sub-centimeter precision (~1e-7 degrees)" do
      coords = [
        {37.7749, -122.4194},
        {51.5074, -0.1278},
        {35.6762, 139.6503},
        {-33.8688, 151.2093},
        {0.0, 0.0},
        {90.0, 180.0},
        {-90.0, -180.0},
        {89.999999, -179.999999},
      ]

      coords.each do |lat, lon|
        h = Geohash.encode_u64(lat, lon)
        bounds = Geohash.decode_u64_bounds(h)
        bounds.contains?(lat, lon).should be_true

        dlat, dlon = Geohash.decode_u64(h)
        {dlat, dlon}.should eq(bounds.center)
        (dlat - lat).abs.should be <= bounds.lat_error + 1e-15
        (dlon - lon).abs.should be <= bounds.lon_error + 1e-15
        (dlat - lat).abs.should be < 1e-7
        (dlon - lon).abs.should be < 1e-7
      end
    end

    it "preserves exact spatial ordering consistent with Base32 lexicographic order" do
      rng = Random::PCG32.new(999_u64)
      samples = Array({String, UInt64, Float64, Float64}).new(200) do
        lat = rng.next_float * 180.0 - 90.0
        lon = rng.next_float * 360.0 - 180.0
        {Geohash.encode(lat, lon, 12), Geohash.encode_u64(lat, lon), lat, lon}
      end

      sorted_by_str = samples.sort_by { |s| s[0] }
      sorted_by_u64 = samples.sort_by { |s| s[1] }

      sorted_by_str.each_with_index do |(str_a, u64_a, _, _), i|
        str_b, u64_b, _, _ = sorted_by_u64[i]
        # Any difference in Base32 string order must strictly match u64 order
        str_a.should eq(str_b)
        u64_a.should eq(u64_b) if str_a == str_b
      end

      # Prefix agreement: top 5*p bits of encode_u64 equal Base32 encode at precision p
      samples.first(25).each do |_, u64, lat, lon|
        (1..12).each do |p|
          b32 = Geohash.encode(lat, lon, p)
          reconstructed = String.build(p) do |io|
            p.times do |i|
              shift = 59 - i * 5
              io.write_byte(Geohash::BASE32.byte_at(((u64 >> shift) & 0x1F_u64).to_i32))
            end
          end
          reconstructed.should eq(b32)
        end
      end
    end
  end

  describe "error handling" do
    it "rejects out-of-range coordinates, NaN, and Infinity" do
      expect_raises(Geohash::Error) { Geohash.encode(90.0001, 0.0) }
      expect_raises(Geohash::Error) { Geohash.encode(-90.0001, 0.0) }
      expect_raises(Geohash::Error) { Geohash.encode(0.0, 180.0001) }
      expect_raises(Geohash::Error) { Geohash.encode(0.0, -180.0001) }
      expect_raises(Geohash::Error) { Geohash.encode(Float64::NAN, 0.0) }
      expect_raises(Geohash::Error) { Geohash.encode(0.0, Float64::NAN) }
      expect_raises(Geohash::Error) { Geohash.encode(Float64::INFINITY, 0.0) }
      expect_raises(Geohash::Error) { Geohash.encode(0.0, -Float64::INFINITY) }

      expect_raises(Geohash::Error) { Geohash.encode_u64(91.0, 0.0) }
      expect_raises(Geohash::Error) { Geohash.encode_u64(0.0, -181.0) }
      expect_raises(Geohash::Error) { Geohash.encode_u64(Float64::NAN, 0.0) }
      expect_raises(Geohash::Error) { Geohash.encode_u64(0.0, Float64::INFINITY) }
    end

    it "rejects precision outside 1..12" do
      expect_raises(Geohash::Error) { Geohash.encode(0.0, 0.0, 0) }
      expect_raises(Geohash::Error) { Geohash.encode(0.0, 0.0, -5) }
      expect_raises(Geohash::Error) { Geohash.encode(0.0, 0.0, 13) }
      expect_raises(Geohash::Error) { Geohash.encode(0.0, 0.0, 100) }
    end

    it "rejects empty strings and invalid Base32 characters" do
      invalid_hashes = ["", "a", "i", "l", "o", "A", "I", "L", "O", "ezs4!", "ezs 42", "ezs\u00e9"]
      invalid_hashes.each do |bad|
        expect_raises(Geohash::Error) { Geohash.decode(bad) }
        expect_raises(Geohash::Error) { Geohash.decode_bounds(bad) }
        expect_raises(Geohash::Error) { Geohash.decode_bbox(bad) }
        expect_raises(Geohash::Error) { Geohash.neighbors(bad) }
        expect_raises(Geohash::Error) { Geohash.neighbor(bad, :n) }
      end
    end

    it "rejects unknown neighbor directions" do
      expect_raises(Geohash::Error) { Geohash.neighbor("ezs42", :north) }
      expect_raises(Geohash::Error) { Geohash.neighbor("ezs42", :up) }
      expect_raises(Geohash::Error) { Geohash.neighbor("ezs42", :invalid) }
    end
  end

  describe "concurrent execution safety" do
    it "runs encode, decode, neighbors, and u64 operations safely across concurrent fibers" do
      workers = 8
      ch = Channel(Bool).new(workers)

      workers.times do |w|
        spawn do
          rng = Random::PCG32.new((1000 + w).to_u64)
          ok = true
          200.times do
            lat = rng.next_float * 170.0 - 85.0
            lon = rng.next_float * 350.0 - 175.0
            h = Geohash.encode(lat, lon, 9)
            b = Geohash.decode_bounds(h)
            ok = false unless b.contains?(lat, lon)
            nb = Geohash.neighbors(h)
            ok = false unless Geohash.neighbor(nb[:ne], :sw) == h
            u = Geohash.encode_u64(lat, lon)
            ok = false unless Geohash.decode_u64_bounds(u).contains?(lat, lon)
          end
          ch.send(ok)
        end
      end

      workers.times do
        ch.receive.should be_true
      end
    end
  end
end
