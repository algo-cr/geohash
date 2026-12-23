require "json"
require "../src/geohash"

struct BenchResult
  include JSON::Serializable

  getter name : String
  getter iterations : Int32
  getter min_ms : Float64
  getter median_ms : Float64
  getter p95_ms : Float64
  getter ops_per_sec : Float64
  getter items_per_sec : Float64
  getter unit : String

  def initialize(
    @name : String,
    @iterations : Int32,
    @min_ms : Float64,
    @median_ms : Float64,
    @p95_ms : Float64,
    @ops_per_sec : Float64,
    @items_per_sec : Float64,
    @unit : String,
  )
  end
end

struct BenchReport
  include JSON::Serializable

  getter shard : String
  getter benchmarks : Array(BenchResult)

  def initialize(@shard : String, @benchmarks : Array(BenchResult))
  end
end

def run_bench(
  name : String,
  items_per_iter : Int64,
  unit : String,
  warmup : Int32 = 2,
  iterations : Int32 = 12,
  &
) : BenchResult
  warmup.times { yield }

  samples = Array(Float64).new(iterations)
  iterations.times do
    t0 = Time.instant
    yield
    samples << (Time.instant - t0).total_milliseconds
  end

  samples.sort!
  min_ms = samples.first
  median_ms = if samples.size.odd?
                samples[samples.size // 2]
              else
                (samples[samples.size // 2 - 1] + samples[samples.size // 2]) / 2.0
              end
  p95_idx = Math.min(samples.size - 1, ((samples.size - 1) * 0.95).ceil.to_i)
  p95_ms = samples[p95_idx]

  safe_median = median_ms > 0.0 ? median_ms : 1e-6
  ops_per_sec = 1000.0 / safe_median
  items_per_sec = items_per_iter.to_f64 * ops_per_sec

  BenchResult.new(
    name: name,
    iterations: iterations,
    min_ms: min_ms.round(3),
    median_ms: median_ms.round(3),
    p95_ms: p95_ms.round(3),
    ops_per_sec: ops_per_sec.round(1),
    items_per_sec: items_per_sec.round(1),
    unit: unit,
  )
end

def emit_report(report : BenchReport, json_mode : Bool) : Nil
  if json_mode
    puts report.to_json
  else
    puts "Benchmark Report: #{report.shard}"
    puts sprintf("%-36s %6s %10s %10s %10s %12s %16s %s",
      "Name", "Iters", "Min(ms)", "Med(ms)", "P95(ms)", "Ops/s", "Throughput", "Unit")
    puts "-" * 116
    report.benchmarks.each do |b|
      puts sprintf("%-36s %6d %10.3f %10.3f %10.3f %12.1f %16.1f %s",
        b.name, b.iterations, b.min_ms, b.median_ms, b.p95_ms, b.ops_per_sec, b.items_per_sec, b.unit)
    end
  end
end

json_mode = ARGV.includes?("--json")
results = [] of BenchResult
sink = 0_u64
fsink = 0.0

rng = Random::PCG32.new(42_u64)
coord_count = 100_000
coords = Array({Float64, Float64}).new(coord_count) do
  {rng.next_float * 180.0 - 90.0, rng.next_float * 360.0 - 180.0}
end
hashes = Array(String).new(coord_count) { |i| Geohash.encode(coords[i][0], coords[i][1], 9) }
u64_hashes = Array(UInt64).new(coord_count) { |i| Geohash.encode_u64(coords[i][0], coords[i][1]) }

# --- 1. encode_p9_100k ---
results << run_bench("encode_p9_100k", coord_count.to_i64, "hashes/s", warmup: 2, iterations: 12) do
  acc = 0_u64
  coord_count.times do |i|
    lat, lon = coords[i]
    h = Geohash.encode(lat, lon, 9)
    acc &+= h.byte_at(0).to_u64
  end
  sink &+= acc
end

# --- 2. decode_p9_100k ---
results << run_bench("decode_p9_100k", coord_count.to_i64, "hashes/s", warmup: 2, iterations: 15) do
  acc = 0.0
  coord_count.times do |i|
    lat, lon = Geohash.decode(hashes[i])
    acc += lat + lon
  end
  fsink += acc
end

# --- 3. decode_bounds_p9_100k ---
results << run_bench("decode_bounds_p9_100k", coord_count.to_i64, "hashes/s", warmup: 2, iterations: 15) do
  acc = 0.0
  coord_count.times do |i|
    b = Geohash.decode_bounds(hashes[i])
    acc += b.min_lat + b.max_lon
  end
  fsink += acc
end

# --- 4. neighbors_p9_50k ---
begin
  n_ops = 50_000
  results << run_bench("neighbors_p9_50k", n_ops.to_i64, "calls/s", warmup: 2, iterations: 10) do
    acc = 0_u64
    n_ops.times do |i|
      nb = Geohash.neighbors(hashes[i])
      acc &+= nb[:n].byte_at(0).to_u64 &+ nb[:sw].byte_at(8).to_u64
    end
    sink &+= acc
  end
end

# --- 5. encode_u64_500k ---
begin
  n_ops = 500_000
  results << run_bench("encode_u64_500k", n_ops.to_i64, "hashes/s", warmup: 2, iterations: 15) do
    acc = 0_u64
    n_ops.times do |i|
      lat, lon = coords[i % coord_count]
      acc ^= Geohash.encode_u64(lat, lon)
    end
    sink ^= acc
  end
end

# --- 6. decode_u64_500k ---
begin
  n_ops = 500_000
  results << run_bench("decode_u64_500k", n_ops.to_i64, "hashes/s", warmup: 2, iterations: 15) do
    acc = 0.0
    n_ops.times do |i|
      lat, lon = Geohash.decode_u64(u64_hashes[i % coord_count])
      acc += lat + lon
    end
    fsink += acc
  end
end

raise "Unexpected sink" if fsink.nan? || sink == 0xDEAD_BEEF_CAFE_BABE_u64
emit_report(BenchReport.new("geohash", results), json_mode)
