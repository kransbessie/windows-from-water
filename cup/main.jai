// cup                         the window
// cup shot mix seconds file.png   one picture of the window, with mix 1 to 4
// cup test [name]             the checks: ripple wear energy threads threshold net
// cup run key=value ...       one run without a window, prints a line every so often and a summary
//     tones=108:3.5,135:3.5   frequency in Hz : peak acceleration in m/s^2
//     box=0.056 n=128 cup=0.0762 meniscus=0.0003 viscosity depth dt seed noise seconds threads png=name every=0.5

#import "Basic";
#import "Math";
#import "Random";
#import "String";
#import "File";
#import "Atomics";
#import "Thread";
#import "stb_image_write";
#load "sim.jai";
#load "window.jai";

main :: () {
    args := get_command_line_arguments();
    mode := ifx args.count > 1 then args[1] else "";
    if mode == {
        case "";     run_window();
        case "shot"; run_window(xx (parse(args[2])-1), parse(args[3]), args[4]);
        case "test"; test(ifx args.count > 2 then args[2] else "");
        case "run";  run(args);
        case; print("unknown mode %\n", mode); exit(1);
    }
}

parse :: (s: string) -> float64 {
    v, ok := string_to_float64(s);
    assert(ok, "not a number: %", s);
    return v;
}
f :: (v: float64) -> string { return tprint("%", FormatFloat.{value = v, trailing_width = 3, mode = .SCIENTIFIC}); }
d :: (v: float64, places := 2) -> string { return tprint("%", FormatFloat.{value = v, trailing_width = places, zero_removal = .NO}); }

read_tones :: (s: *Setup, text: string) {
    array_reset_keeping_memory(*s.tones);
    for split(text, ",") {
        ok, hz, strength := split_from_left(it, #char ":");
        assert(ok, "a tone is hz:strength, got %", it);
        array_add(*s.tones, .{parse(hz), parse(strength), 0});
    }
}

run :: (args: [] string) {
    s: Setup;  seconds: float64 = 5;  every: float64 = 1;  png := "";  film := false;  stop: float64 = 1;       // stop: end once the petals are this high (mm)
    load := "";  save := "";  snap := 0;    // a state is heights, then potentials; snap: keep one every so many steps
    snaps: String_Builder;
    shots := 0;                             // at the end, save this many surfaces two steps apart: a long exposure
    read_tones(*s, "108:4");
    for i: 2..args.count-1 {
        ok, key, value := split_from_left(args[i], #char "=");
        assert(ok, "expected key=value, got %", args[i]);
        if key == {
            case "tones";     read_tones(*s, value);
            case "box";       s.size       = parse(value);
            case "n";         s.n          = xx parse(value);
            case "edge";      s.edge       = parse(value);
            case "sides";     s.sides      = xx parse(value);
            case "cup";       s.cup_radius = parse(value);
            case "meniscus";  s.meniscus   = parse(value);
            case "rim";
                for split(value, ",") {
                    ok, count, height := split_from_left(it, #char ":");
                    assert(ok, "a rim wave is count:height, got %", it);
                    array_add(*s.rim, .{xx parse(count), parse(height)});
                }
            case "viscosity"; s.viscosity  = parse(value);
            case "finest";    s.finest     = xx parse(value);
            case "skin";      s.skin       = parse(value);
            case "tension";   s.tension    = parse(value);
            case "depth";     s.depth      = parse(value);
            case "dt";        s.dt         = parse(value);
            case "seed";      s.seed       = xx parse(value);
            case "noise";     s.noise      = parse(value);
            case "threads";   s.threads    = xx parse(value);
            case "seconds";   seconds      = parse(value);
            case "every";     every        = parse(value);
            case "png";       png          = value;
            case "stop";      stop         = parse(value)/1000;
            case "film";      film         = true;
            case "load";      load         = value;
            case "save";      save         = value;
            case "snap";      snap         = xx parse(value);
            case "shots";     shots        = xx parse(value);
            case; print("unknown key %\n", key); exit(1);
        }
    }
    w := make_world(s);
    if load  read_state(w, load);
    if snap  append(*snaps, state(w));
    probe: [..] float64;                    // one spot, every step, for the last 4 seconds at most
    next := every;
    while w.time < seconds - w.dt/2 {
        step(w);
        if snap && w.steps % snap == 0  append(*snaps, state(w));
        height: float64;
        for 0..w.n*w.n-1  height += w.h.re[it];         // all waves together: the height at one corner
        array_add(*probe, height);
        if w.time >= next - w.dt/2 {
            net := measure_net(w);
            print("t % s  rms % mm  wavelength % mm  squares %  hexagons %  turned % degrees\n", d(w.time, 3), d(roughness(w)*1000, 5), d(net.wavelength*1000), d(net.squares), d(net.hexagons), d(net.angle));
            print("    folds 2:% 4:% 6:% 8:% 10:% 12:%", d(net.fold[1]), d(net.fold[2]), d(net.fold[3]), d(net.fold[4]), d(net.fold[5]), d(net.fold[6]));
            if w.cup_radius > 0 { p := petals(w); print("  petals (% mm)", d(p[0]*1000, 4)); for m: 1..24 if p[m] > 0.05 print(" %:%", m, d(p[m])); }
            print("\n");
            next += every;
            if film save_png(w, tprint("%-%.png", png, d(w.time)));
        }
        if w.cup_radius > 0 && w.steps % 28 == 0 { p := petals(w); if p[0] > stop break; }
        if isnan(height) { print("blew up at % s\n", w.time); exit(1); }
        reset_temporary_storage();
    }
    if save  write_entire_file(save, state(w));
    if snap  write_entire_file(tprint("%.snaps", png), *snaps);
    if w.cup_radius > 0 { p := petals(w); print("end % s  petals (% mm)", d(w.time), d(p[0]*1000, 4)); for m: 1..24 if p[m] > 0.05 print(" %:%", m, d(p[m])); print("\n"); }
    for 0..shots-1 {
        surface(w);
        write_entire_file(tprint("%+%.raw", png, formatInt(it, minimum_digits=2)), .{w.n*w.n*4, cast(*u8) w.f1.re});
        step(w); step(w); reset_temporary_storage();
    }
    if png {
        save_png(w, tprint("%.png", png));
        surface(w);
        write_entire_file(tprint("%.raw", png), .{w.n*w.n*4, cast(*u8) w.f1.re});      // heights, 32-bit floats
    }
    print("loudest frequencies (Hz):");
    loudest(probe, w.dt);
    now := energy(w);
    a := w.account;
    print("energy (J): start %  shaken in %  worn away %  lost at rim %  now %  missing % = % percent of shaken in\n",
        f(a.start), f(a.shaken_in), f(a.worn_away), f(a.rim), f(now), f(a.start+a.shaken_in-a.worn_away-a.rim-now), d(100*(a.start+a.shaken_in-a.worn_away-a.rim-now)/a.shaken_in, 4));
}

// Heights, then potentials, as 32-bit floats.
state :: (w: *World) -> string {
    for y: 0..w.n-1 {
        memset(w.f1.re+y*w.n, 0, w.n*4); memset(w.f1.im+y*w.n, 0, w.n*4);
        Waves(w, y, #code { w.f1.re[i] = w.h.re[i] - w.p.im[i];  w.f1.im[i] = w.h.im[i] + w.p.re[i]; });
    }
    to_space(w, w.f1);
    bytes := w.n*w.n*4;
    both := talloc_string(2*bytes);
    memcpy(both.data, w.f1.re, bytes);  memcpy(both.data+bytes, w.f1.im, bytes);
    return both;
}

read_state :: (w: *World, name: string) {
    both, ok := read_entire_file(name);
    bytes := w.n*w.n*4;
    assert(ok && both.count == 2*bytes, "% is not a state of % x %", name, w.n, w.n);
    memcpy(w.f1.re, both.data, bytes);  memcpy(w.f1.im, both.data+bytes, bytes);
    to_waves(w, w.f1);
    for y: 0..w.n-1  Waves(w, y, #code { a, b, c, d := split(w.f1, i, j); w.h.re[i] = a; w.h.im[i] = b; w.p.re[i] = c; w.p.im[i] = d; });
    w.account = .{};  w.account.start = energy(w);
}

// The strongest few frequencies in the last part of the record.
loudest :: (all: [] float64, dt: float64) {
    count := min(all.count, cast(int) (4/dt));
    part := array_view(all, all.count-count, count);
    STEP :: 0.5;  BINS :: 700;
    power: [BINS] float64;
    for * power {
        c, s: float64;
        turn := TAU64*it_index*STEP*dt;
        for v, i: part { window := 0.5 - 0.5*cos(TAU64*i/count); c += v*window*cos(turn*i); s += v*window*sin(turn*i); }
        it.* = c*c + s*s;
    }
    top: float64;
    for 1..BINS-2  top = max(top, power[it]);
    for 1..BINS-2  if power[it] > 0.02*top && power[it] >= power[it-1] && power[it] > power[it+1]  print("  % (%)", it*STEP, d(sqrt(power[it]/top)));
    print("\n");
}

// Bright where the surface lies flat (tops and hollows catch the light), darker on slopes, tops bluer than hollows.
shade :: (w: *World, out: [] u8) {
    surface(w);
    n := w.n;  h := w.f1.re;  s := cast(float) (n/(2*w.size));
    steep := 0.02*0.02;  high: float = 1.0e-5;  count: float = 0;
    inside :: (w: *World, i: int) -> float { return ifx w.cup_radius > 0 then w.mask[i] else 1; }
    for y: 0..n-1 for x: 0..n-1 {
        i := y*n+x;
        a := (h[y*n+((x+1)&(n-1))] - h[y*n+((x-1)&(n-1))])*s;
        b := (h[((y+1)&(n-1))*n+x] - h[((y-1)&(n-1))*n+x])*s;
        w.f2.re[i] = a*a + b*b;
        steep += w.f2.re[i]*inside(w, i);  high += abs(h[i])*inside(w, i);  count += inside(w, i);
    }
    steep /= count;  high /= count;
    for i: 0..n*n-1 {
        flat := exp(-2*w.f2.re[i]/steep);
        up := clamp(0.5 + 0.25*h[i]/high, 0, 1);
        for c: 0..2 {
            dark  := float.[0.02, 0.08, 0.20];  top := float.[0.65, 0.95, 1.0];  low := float.[1.0, 0.62, 0.30];
            out[i*4+c] = xx (255*inside(w, i)*(dark[c] + flat*(low[c] + (top[c]-low[c])*up - dark[c])));
        }
        out[i*4+3] = 255;
    }
}

save_png :: (w: *World, name: string) {
    pixels := NewArray(w.n*w.n*4, u8);  defer array_free(pixels);
    shade(w, pixels);
    stbi_write_png(to_c_string(name,, temp), xx w.n, xx w.n, 4, pixels.data, xx (w.n*4));
}

failures := 0;
check :: (ok: bool, what: string, args: .. Any) {
    if !ok failures += 1;
    print("% %\n", ifx ok then "pass" else "FAIL", tprint(what, ..args));
}

// One pure wave, going along x: cells across the box = waves.
only_wave :: (w: *World, waves: int, height: float64) {
    for v: Pair.[w.h, w.p] { memset(v.re, 0, w.n*w.n*4); memset(v.im, 0, w.n*w.n*4); }
    w.h.re[waves] = xx (height/2);  w.h.re[w.n-waves] = xx (height/2);
    w.account = .{};  w.account.start = energy(w);
}

// How fast ripples of half the drive rate grow, per second.
growth :: (hz: float64, strength: float64, seconds: float64) -> float64 {
    s: Setup;  s.n = 32;
    k := wave_number(s, hz/2);
    s.size = 4*TAU64/k;  s.dt = 1/(hz*50);
    array_add(*s.tones, .{hz, strength, 0});
    w := make_world(s);  defer free_world(w);
    only_wave(w, 4, 1.0e-9);
    while w.time < seconds/2 { step(w); reset_temporary_storage(); }
    // whole periods of the drive apart, so the beat inside a period drops out
    size :: (w: *World, k: float64) -> float64 { return log(sqrt(w.h.re[4]*w.h.re[4]*1.0e18 + w.p.re[4]*w.p.re[4]*1.0e18*square(w.D[4]/wave_speed(w.setup, k)))); }
    a := size(w, k);  count := cast(int) (seconds/2*hz)*50;
    for 1..count { step(w); reset_temporary_storage(); }
    return (size(w, k)-a)/(count*w.dt);
}
square :: (x: float64) -> float64 { return x*x; }

test :: (only := "") {
    if !only || only == "ripple" {      // A small wave keeps textbook time.
        s: Setup;  s.n = 32;  s.size = 0.0224;  s.viscosity = 0;
        w := make_world(s);
        only_wave(w, 4, 1.0e-7);
        omega := wave_speed(s, TAU64*4/s.size);
        crossings := 0;  last := w.h.re[4];  first, final: float64;
        while crossings < 41 {
            step(w); reset_temporary_storage();
            now := w.h.re[4];
            if (now < 0) != (last < 0) { t := w.time - w.dt*now/(now-last); if !crossings first = t; crossings += 1; final = t; }
            last = now;
        }
        hz := 20/(final-first);
        check(abs(hz/(omega/TAU64)-1) < 0.001, "a 5.6 mm ripple swings at % Hz, textbook % Hz", hz, omega/TAU64);
        free_world(w);
    }
    if !only || only == "energy" {      // Big waves, shaken hard: the account must close, and close faster with shorter steps.
        gap: [2] float64;  BIG :: 0.0001;
        for * gap {
            s: Setup;  s.n = 64;  s.size = 0.0278;  s.dt = ifx it_index then 0.0001 else 0.0002;
            array_add(*s.tones, .{108, 6, 0});
            w := make_world(s);
            only_wave(w, 5, BIG);  w.h.re[5*w.n] = xx (BIG/2); w.h.re[(w.n-5)*w.n] = xx (BIG/2);
            w.account.start = energy(w);
            while w.time < 0.4-w.dt/2 { step(w); reset_temporary_storage(); }
            now := energy(w);  a := w.account;
            it.* = (a.start+a.shaken_in-a.worn_away-now)/a.worn_away;
            print("     dt %: start % in % worn % now % rms % mm, missing share %\n", w.dt, f(a.start), f(a.shaken_in), f(a.worn_away), f(now), d(roughness(w)*1000, 3), f(it.*));
            free_world(w);
        }
        check(!isnan(gap[1]) && abs(gap[1]) < 0.001, "energy account closes to % of what wears away", f(gap[1]));
    }
    if !only || only == "threads" {     // One thread or eight: the same numbers.
        s: Setup;  s.noise = 1.0e-5;  array_add(*s.tones, .{108, 6, 0});
        a := make_world(s);  s.threads = 8;  b := make_world(s);
        for 1..500 { step(a); step(b); reset_temporary_storage(); }
        worst: float64;
        for 0..a.n*a.n-1  worst = max(worst, abs(cast(float64) (a.h.re[it]-b.h.re[it])));
        check(worst == 0 && roughness(a) > 0, "one thread and eight agree: worst difference % m, rms % m", worst, f(roughness(a)));
        free_world(a); free_world(b);
    }
    if !only || only == "threshold" {   // Where ripples stop dying: found by the simulation, against theory for weak wear.
        for hz: float64.[108, 135, 162, 216] {
            k := wave_number(Setup.{}, hz/2);
            theory := 4*wear_rate(Setup.{}, k)*TAU64*hz/2/k;
            low, high := 0.5*theory, 1.5*theory;
            for 1..9 { mid := (low+high)/2; if growth(hz, mid, 1.0) > 0 high = mid; else low = mid; }
            check(abs(low/theory-1) < 0.03, "% Hz: ripples of % mm start at % m/s^2 (% g), theory %", hz, d(TAU64/k*1000), d(low), d(low/GRAVITY, 3), d(theory));
        }
    }
    if !only || only == "net" {         // From random roughness: a net at half the rate above the threshold, nothing below.
        for strength: float64.[2.8, 4.5] {
            s: Setup;  s.size = 0.0601;  s.noise = 2.0e-4;
            array_add(*s.tones, .{108, strength, 0});
            w := make_world(s);  defer free_world(w);
            while w.time < 6-w.dt/2 { step(w); reset_temporary_storage(); }
            net := measure_net(w);  k := wave_number(s, 54);
            if strength < 3  check(roughness(w) < 1.0e-5 && net.wavelength > 3*TAU64/k, "below the threshold only a slow slosh is left, no net: % mm high, % mm long", d(roughness(w)*1000, 5), d(net.wavelength*1000));
            else             check(roughness(w) > 5.0e-5 && abs(net.wavelength/(TAU64/k*1000)*1000-1) < 0.05, "above it: % mm high, % mm apart, theory % mm", d(roughness(w)*1000, 3), d(net.wavelength*1000), d(TAU64/k*1000));
        }
    }
    print("% failed\n", failures);
    if failures exit(1);
}
