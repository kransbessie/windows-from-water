// The surface of shaken water. Local laws only: water flows under the surface without swirling,
// gravity and surface tension pull it flat, viscosity wears waves down, and shaking makes gravity
// stronger and weaker. Nothing here knows about nets, squares or half the drive rate.
//
// h = height of the surface, p = velocity potential on it, D = the operator |k| tanh(|k| depth).
// Steepness is kept to third order, as in Zhang and Vinals, J. Fluid Mech. 336 (1997).

GRAVITY :: 9.81;
DENSITY :: 1000.0;

Tone :: struct { hz: float64; strength: float64; phase: float64; }      // strength: peak acceleration, m/s^2

Wave :: struct { count: int; height: float64; }                         // height*cos(count*angle), in m

Setup :: struct {
    n         := 128;                   // cells a side, a power of two
    size      : float64 = 0.056;        // m, the box; its edges wrap round
    depth     : float64 = 0.01524;      // 0.6 inch
    viscosity : float64 = 1.0e-6;       // m^2/s
    finest    := 0;                     // leave out waves numbered above this; 0: a third of n
    skin      : float64 = 0;            // 0: clean, 1: under a film that does not stretch
    tension   : float64 = 7.2e-5;       // surface tension / density, m^3/s^2 (clean water at 25 C)
    dt        : float64 = 1.0/2700;     // 100 steps are one common period of 108, 135, 162 and 216 Hz
    noise     : float64 = 1.0e-7;       // m, the starting roughness
    seed      : u64 = 1;
    cup_radius: float64 = 0;            // 0: no rim, else the water sticks to a round wall
    meniscus  : float64 = 0;            // m, how far it climbs that wall
    sides     : int = 0;                // 0: a round cup, else straight walls, cup_radius from the middle
    edge      : float64 = 0.2;           // cells over which the rim takes hold
    rim       : [..] Wave;              // the rim rises and falls round the cup, on top of the meniscus
    tones     : [..] Tone;
    threads   := 1;
}

Pair :: struct { re: *float; im: *float; }

World :: struct {
    using setup: Setup;
    time: float64;
    steps: int;
    cut: int;                           // waves numbered above this are left out, so products stay exact
    k, D, gamma: *float;                // per wave
    e11, e12, e21, e22: *float;         // half a step of the plain waves, solved exactly
    h, p: Pair;                         // waves now
    f1, f2, f3, f4, g1, g2, g3, g4: Pair;
    sh, sp, nh, np, th, tp, ah, ap: Pair;
    mask: *float;
    climb: *float;                      // where the water is held at the wall, by angle
    cos_table, sin_table: *float;
    scratch: [] *float;                 // two buffers per thread

    // what the running job works on
    job: (w: *World, i: int, thread: int);
    fft: Pair;  inverse: bool;
    in_h, in_p, out_h, out_p: Pair;
    push: float;
    sums: [] Sums;                      // per thread
    weight: float64;
    pool: Pool;
    volume: float64;                    // inside the rim, in cell heights
    raise, even: float;

    account: struct { start, shaken_in, worn_away, rim: float64; }
}

Sums :: struct { work, wear, energy: float64; pad: [5] float64; }

// ---- threads: everyone takes tickets, counting down; at zero the job is out of tickets ----

Pool :: struct {
    threads: [] Thread;
    tickets, done, round: int;
    quit: bool;
}

pool_work :: (w: *World, thread: int) {
    while true {
        ticket := atomic_add(*w.pool.tickets, -1);
        if ticket <= 0 break;
        w.job(w, ticket-1, thread);
        atomic_add(*w.pool.done, 1);
    }
}

go :: (w: *World, count: int, job: (w: *World, i: int, thread: int)) {
    if w.threads == 1 { for 0..count-1 job(w, it, 0); return; }
    w.job = job;
    atomic_write(*w.pool.done, 0);
    atomic_write(*w.pool.tickets, count);      // last: from here a ticket is for this job
    atomic_add(*w.pool.round, 1);
    pool_work(w, 0);
    while atomic_read(*w.pool.done) < count  #asm { pause; }
}

worker :: (t: *Thread) -> s64 {
    w := cast(*World) t.data;
    seen := 0;  idle := 0;
    while !w.pool.quit {
        r := atomic_read(*w.pool.round);
        if r == seen { idle += 1; if idle > 20000 sleep_milliseconds(1); else #asm { pause; } continue; }
        seen = r;  idle = 0;
        pool_work(w, t.index);
    }
    return 0;
}

// ---- Fourier transform: eight columns or rows at a time ----

// One buffer element is eight real parts, then eight imaginary parts (64 bytes).
fft8 :: (w: *World, x_: *float, y_: *float) -> *float {
    x := cast(*u8) x_;  y := cast(*u8) y_;
    n := w.n;  s := 1;
    tw: [48] float;
    while n >= 4 {
        m := n/4;
        for q: 0..m-1 {
            for j: 1..3 {
                c := w.cos_table[j*q*s];  d := -w.sin_table[j*q*s];
                for l: 0..7 { tw[(j-1)*16+l] = c; tw[(j-1)*16+8+l] = d; }
            }
            t := tw.data;
            a := x + 64*s*q;  b := a + 64*s*m;  c := b + 64*s*m;  d := c + 64*s*m;
            e := y + 64*s*4*q;  f := e + 64*s;  g := f + 64*s;  h := g + 64*s;
            o := 0;  end := 64*s;
            while o < end {
                #asm AVX, AVX2 {
                    movups.y ar:, [a+o*1];  movups.y ai:, [a+o*1+32];
                    movups.y cr:, [c+o*1];  movups.y ci:, [c+o*1+32];
                    addps.y  pr:, ar, cr;   addps.y  pi:, ai, ci;
                    subps.y  mr:, ar, cr;   subps.y  mi:, ai, ci;
                    movups.y br:, [b+o*1];  movups.y bi:, [b+o*1+32];
                    movups.y dr:, [d+o*1];  movups.y di:, [d+o*1+32];
                    addps.y  qr:, br, dr;   addps.y  qi:, bi, di;
                    subps.y  br, br, dr;    subps.y  bi, bi, di;
                    addps.y  ar, pr, qr;    addps.y  ai, pi, qi;
                    movups.y [e+o*1], ar;   movups.y [e+o*1+32], ai;
                    subps.y  pr, pr, qr;    subps.y  pi, pi, qi;         // times w2
                    mulps.y  ar, pr, [t+64];  mulps.y cr, pi, [t+96];  subps.y ar, ar, cr;
                    mulps.y  ai, pr, [t+96];  mulps.y ci, pi, [t+64];  addps.y ai, ai, ci;
                    movups.y [g+o*1], ar;   movups.y [g+o*1+32], ai;
                    addps.y  pr, mr, bi;    subps.y  pi, mi, br;         // (a-c) - i(b-d), times w1
                    mulps.y  ar, pr, [t+0];   mulps.y cr, pi, [t+32];  subps.y ar, ar, cr;
                    mulps.y  ai, pr, [t+32];  mulps.y ci, pi, [t+0];   addps.y ai, ai, ci;
                    movups.y [f+o*1], ar;   movups.y [f+o*1+32], ai;
                    subps.y  pr, mr, bi;    addps.y  pi, mi, br;         // (a-c) + i(b-d), times w3
                    mulps.y  ar, pr, [t+128]; mulps.y cr, pi, [t+160]; subps.y ar, ar, cr;
                    mulps.y  ai, pr, [t+160]; mulps.y ci, pi, [t+128]; addps.y ai, ai, ci;
                    movups.y [h+o*1], ar;   movups.y [h+o*1+32], ai;
                }
                o += 64;
            }
        }
        n /= 4;  s *= 4;
        x, y = y, x;
    }
    #asm AVX { zeroupper; }
    if n == 2 {
        a := cast(*float) x;  b := a + 16*s;  c := cast(*float) y;  d := c + 16*s;
        for i: 0..16*s-1 { u := a[i]; v := b[i]; c[i] = u+v; d[i] = u-v; }
        x, y = y, x;
    }
    return cast(*float) x;
}

skipped :: inline (w: *World, block: int) -> bool { return block*8 > w.cut && block*8+7 < w.n - w.cut; }

columns :: (w: *World, block: int, thread: int) {
    if skipped(w, block) return;
    n := w.n;
    re := w.fft.re + block*8;  im := w.fft.im + block*8;
    if w.inverse  re, im = im, re;
    x := w.scratch[thread*2];
    for y: 0..n-1 { memcpy(x+y*16, re+y*n, 32); memcpy(x+y*16+8, im+y*n, 32); }
    r := fft8(w, x, w.scratch[thread*2+1]);
    for y: 0..n-1 { memcpy(re+y*n, r+y*16, 32); memcpy(im+y*n, r+y*16+8, 32); }
}

rows :: (w: *World, block: int, thread: int) {
    n := w.n;
    re := w.fft.re + block*8*n;  im := w.fft.im + block*8*n;
    if w.inverse  re, im = im, re;
    x := w.scratch[thread*2];
    for l: 0..7 { a := re+l*n; b := im+l*n; for i: 0..n-1 { x[i*16+l] = a[i]; x[i*16+8+l] = b[i]; } }
    r := fft8(w, x, w.scratch[thread*2+1]);
    scale := ifx w.inverse then cast(float)1 else 1.0/(n*n);
    for l: 0..7 { a := re+l*n; b := im+l*n; for i: 0..n-1 { a[i] = r[i*16+l]*scale; b[i] = r[i*16+8+l]*scale; } }
}

to_space :: (w: *World, f: Pair) { w.fft = f; w.inverse = true;  go(w, w.n/8, columns); go(w, w.n/8, rows); }
to_waves :: (w: *World, f: Pair) { w.fft = f; w.inverse = false; go(w, w.n/8, rows); go(w, w.n/8, columns); }

// ---- the laws ----

number :: inline (w: *World, i: int) -> int { return ifx i <= w.n/2 then i else i - w.n; }

// Two real fields travel as one complex one. This takes them apart again at wave i, whose opposite is j.
split :: inline (f: Pair, i: int, j: int) -> ar: float, ai: float, br: float, bi: float {
    r := f.re[i]; s := f.im[i]; t := f.re[j]; u := f.im[j];
    return 0.5*(r+t), 0.5*(s-u), 0.5*(s+u), 0.5*(t-r);
}

// Runs body for every kept wave in row y, with i, j (opposite wave), kx and ky.
Waves :: (w: *World, y: int, body: Code) #expand {
    inner :: #scope_make(#scope_parent(body));
    n := w.n;  unit := cast(float) (TAU/w.size);
    if abs(number(w, y)) <= w.cut {
        ky := unit*number(w, y);
        opposite := ((n-y) & (n-1))*n;
        i, j: int;  kx: float;
        #scope_bind(inner)(i, j, kx, ky);
        for x: 0..n-1 {
            if x > w.cut && x < n-w.cut continue;
            i = y*n + x;
            if w.k[i] < 0 continue;
            j = opposite + ((n-x) & (n-1));
            kx = unit*number(w, x);
            #insert,scope(inner) body;
        }
    }
}

first_fields :: (w: *World, y: int, thread: int) {
    n := w.n;
    for v: Pair.[w.f1, w.f2, w.f3] { memset(v.re+y*n, 0, n*4); memset(v.im+y*n, 0, n*4); }
    h := w.in_h; p := w.in_p; f1 := w.f1; f2 := w.f2; f3 := w.f3; D := w.D;
    Waves(w, y, #code {
        hr := h.re[i]; hi := h.im[i]; pr := p.re[i]; pi := p.im[i];
        f1.re[i] = hr - D[i]*pi;       f1.im[i] = hi + D[i]*pr;            // height, upward speed
        f2.re[i] = -kx*hi - ky*hr;     f2.im[i] = kx*hr - ky*hi;           // slopes
        f3.re[i] = -kx*pi - ky*pr;     f3.im[i] = kx*pr - ky*pi;           // sideways speeds
    });
}

first_products :: (w: *World, y: int, thread: int) {
    for i: y*w.n..(y+1)*w.n-1 {
        a := w.f1.re[i]*w.f1.im[i];
        w.g1.re[i] = a;  w.g1.im[i] = a*w.f1.re[i];
    }
}

second_fields :: (w: *World, y: int, thread: int) {
    n := w.n;
    memset(w.f4.re+y*n, 0, n*4); memset(w.f4.im+y*n, 0, n*4);
    p := w.in_p; f4 := w.f4; g1 := w.g1; D := w.D; k := w.k;
    Waves(w, y, #code {
        ar, ai, br, bi := split(g1, i, j);
        k2 := k[i]*k[i];
        f4.re[i] = D[i]*ar + k2*p.im[i];
        f4.im[i] = D[i]*ai - k2*p.re[i];
    });
}

second_products :: (w: *World, y: int, thread: int) {
    for i: y*w.n..(y+1)*w.n-1 {
        h := w.f1.re[i]; up := w.f1.im[i]; hx := w.f2.re[i]; hy := w.f2.im[i];
        px := w.f3.re[i]; py := w.f3.im[i]; q := w.f4.re[i]; l := w.f4.im[i];
        s := hx*hx + hy*hy;
        w.g2.re[i] = h*px;  w.g2.im[i] = h*py;
        w.g3.re[i] = h*(q + 0.5*h*l);
        w.g3.im[i] = 0.5*(up*up - px*px - py*py) - up*(h*l + q);
        w.g4.re[i] = hx*s;  w.g4.im[i] = hy*s;
    }
}

collect :: (w: *World, y: int, thread: int) {
    n := w.n;
    h := w.in_h; p := w.in_p; oh := w.out_h; op := w.out_p;
    g1 := w.g1; g2 := w.g2; g3 := w.g3; g4 := w.g4; D := w.D; k := w.k; gamma := w.gamma; push := w.push;
    T := cast(float) w.tension;
    work, wear, energy: float64;
    Waves(w, y, #code {
        ar, ai, br, bi := split(g1, i, j);
        ur, ui, vr, vi := split(g2, i, j);
        cr, ci, dr, di := split(g3, i, j);
        xr, xi, yr, yi := split(g4, i, j);
        k2 := k[i]*k[i];
        hr := h.re[i]; hi := h.im[i]; pr := p.re[i]; pi := p.im[i];
        if !i { oh.re[0] = 0; oh.im[0] = 0; op.re[0] = 0; op.im[0] = 0; continue; }     // the average only shifts
        nr := kx*ui + ky*vi - 0.5*k2*br + D[i]*(cr - ar);
        ni := -kx*ur - ky*vr - 0.5*k2*bi + D[i]*(ci - ai);
        mr := dr + 0.5*T*(kx*xi + ky*yi);
        mi := di - 0.5*T*(kx*xr + ky*yr);
        // energy account: how fast it changes with height and with potential
        back := cast(float) GRAVITY + T*k2;
        rise_r := nr + D[i]*pr;  rise_i := ni + D[i]*pi;
        work   -= push*(hr*rise_r + hi*rise_i);
        wear   += gamma[i]*(pr*rise_r + pi*rise_i + hr*(back*hr - mr) + hi*(back*hi - mi));
        energy += 0.5*(pr*rise_r + pi*rise_i + back*(hr*hr + hi*hi));
        oh.re[i] = nr;  oh.im[i] = ni;
        op.re[i] = mr - push*hr;
        op.im[i] = mi - push*hi;
    });
    s := *w.sums[thread];
    s.work += work;  s.wear += wear;  s.energy += energy;
}

shaking :: (w: *World, t: float64) -> float64 {
    a: float64;
    for w.tones  a += it.strength*cos(TAU64*it.hz*t + it.phase);
    return a;
}

// Everything except the plain waves. Adds to the energy account with this weight (seconds).
changes :: (w: *World, h: Pair, p: Pair, out_h: Pair, out_p: Pair, t: float64, weight: float64) {
    w.in_h = h; w.in_p = p; w.out_h = out_h; w.out_p = out_p;
    w.push = cast(float) shaking(w, t);
    n := w.n;
    go(w, n, first_fields);
    to_space(w, w.f1); to_space(w, w.f2); to_space(w, w.f3);
    go(w, n, first_products);
    to_waves(w, w.g1);
    go(w, n, second_fields);
    to_space(w, w.f4);
    go(w, n, second_products);
    to_waves(w, w.g2); to_waves(w, w.g3); to_waves(w, w.g4);
    for * w.sums  it.* = .{};
    go(w, n, collect);
    joules := DENSITY*w.size*w.size;
    for w.sums { w.account.shaken_in += weight*joules*it.work; w.account.worn_away += weight*joules*it.wear; }
}

energy :: (w: *World) -> float64 {
    changes(w, w.h, w.p, w.ah, w.ap, w.time, 0);
    e: float64;
    for w.sums  e += it.energy;
    s: float64;
    for i: 0..w.n*w.n-1 { a := w.f2.re[i]*w.f2.re[i] + w.f2.im[i]*w.f2.im[i]; s += a*a; }
    return DENSITY*w.size*w.size*(e - w.tension/8*s/(w.n*w.n));
}

// Half a step of plain waves.
glide :: inline (w: *World, i: int, to_h: Pair, to_p: Pair, hr: float, hi: float, pr: float, pi: float) {
    a := w.e11[i]; b := w.e12[i]; c := w.e21[i]; d := w.e22[i];
    to_h.re[i] = a*hr + b*pr;  to_h.im[i] = a*hi + b*pi;
    to_p.re[i] = c*hr + d*pr;  to_p.im[i] = c*hi + d*pi;
}

stage1 :: (w: *World, y: int, thread: int) {
    H := cast(float) (w.dt/2);
    Waves(w, y, #code {
        // s = glide(u),  t = glide(u + dt/2 a),  a (sum so far) = glide(u + dt/6 a)
        hr := w.h.re[i]; hi := w.h.im[i]; pr := w.p.re[i]; pi := w.p.im[i];
        ar := w.nh.re[i]; ai := w.nh.im[i]; br := w.np.re[i]; bi := w.np.im[i];
        glide(w, i, w.sh, w.sp, hr, hi, pr, pi);
        glide(w, i, w.th, w.tp, hr+H*ar, hi+H*ai, pr+H*br, pi+H*bi);
        S := H/3;
        glide(w, i, w.ah, w.ap, hr+S*ar, hi+S*ai, pr+S*br, pi+S*bi);
    });
}

add_to_sum :: inline (w: *World, i: int, s: float) {
    w.ah.re[i] += s*w.nh.re[i]; w.ah.im[i] += s*w.nh.im[i]; w.ap.re[i] += s*w.np.re[i]; w.ap.im[i] += s*w.np.im[i];
}

stage2 :: (w: *World, y: int, thread: int) {
    H := cast(float) (w.dt/2);
    Waves(w, y, #code {
        w.th.re[i] = w.sh.re[i] + H*w.nh.re[i]; w.th.im[i] = w.sh.im[i] + H*w.nh.im[i];
        w.tp.re[i] = w.sp.re[i] + H*w.np.re[i]; w.tp.im[i] = w.sp.im[i] + H*w.np.im[i];
        add_to_sum(w, i, H*2/3);
    });
}

stage3 :: (w: *World, y: int, thread: int) {
    H := cast(float) w.dt;
    Waves(w, y, #code {
        glide(w, i, w.th, w.tp, w.sh.re[i]+H*w.nh.re[i], w.sh.im[i]+H*w.nh.im[i], w.sp.re[i]+H*w.np.re[i], w.sp.im[i]+H*w.np.im[i]);
        add_to_sum(w, i, H/3);
        glide(w, i, w.ah, w.ap, w.ah.re[i], w.ah.im[i], w.ap.re[i], w.ap.im[i]);
    });
}

stage4 :: (w: *World, y: int, thread: int) {
    H := cast(float) w.dt;
    Waves(w, y, #code {
        add_to_sum(w, i, H/6);
        w.h.re[i] = w.ah.re[i]; w.h.im[i] = w.ah.im[i]; w.p.re[i] = w.ap.re[i]; w.p.im[i] = w.ap.im[i];
    });
}

step :: (w: *World) {
    t := w.time;  dt := w.dt;  n := w.n;
    changes(w, w.h, w.p, w.nh, w.np, t, dt/6);          go(w, n, stage1);
    changes(w, w.th, w.tp, w.nh, w.np, t+dt/2, dt/3);   go(w, n, stage2);
    changes(w, w.th, w.tp, w.nh, w.np, t+dt/2, dt/3);   go(w, n, stage3);
    changes(w, w.th, w.tp, w.nh, w.np, t+dt, dt/6);     go(w, n, stage4);
    if w.cup_radius > 0 hold_rim(w);
    w.steps += 1;
    w.time = w.steps*dt;
}

plain_energy :: (w: *World) -> float64 {
    for * w.sums  it.* = .{};
    go(w, w.n, (w: *World, y: int, thread: int) {
        T := cast(float) w.tension;  G :: cast(float) GRAVITY;
        e: float64;
        Waves(w, y, #code {
            e += 0.5*(w.D[i]*(w.p.re[i]*w.p.re[i] + w.p.im[i]*w.p.im[i]) + (G + T*w.k[i]*w.k[i])*(w.h.re[i]*w.h.re[i] + w.h.im[i]*w.h.im[i]));
        });
        w.sums[thread].energy += e;
    });
    total: float64;
    for w.sums  total += it.energy;
    return total*DENSITY*w.size*w.size;
}

// The water sticks to the wall at the height of its meniscus, and stands still outside.
hold_rim :: (w: *World) {
    before := plain_energy(w);
    go(w, w.n, (w: *World, y: int, thread: int) {
        n := w.n;
        memset(w.f1.re+y*n, 0, n*4); memset(w.f1.im+y*n, 0, n*4);
        Waves(w, y, #code { w.f1.re[i] = w.h.re[i] - w.p.im[i];  w.f1.im[i] = w.h.im[i] + w.p.re[i]; });
    });
    to_space(w, w.f1);
    // The walls also hold the water in: the volume stays, and an even pressure moves nothing.
    for * w.sums  it.* = .{};
    go(w, w.n, (w: *World, y: int, thread: int) {       // work: volume, wear: pressure, energy: area
        volume, push, inside: float64;
        for i: y*w.n..(y+1)*w.n-1 { a := w.mask[i]; inside += a; volume += (w.f1.re[i]-w.climb[i])*a; push += w.f1.im[i]*a; }
        s := *w.sums[thread];  s.work += volume;  s.wear += push;  s.energy += inside;
    });
    volume, push, inside: float64;
    for w.sums { volume += it.work; push += it.wear; inside += it.energy; }
    if w.steps == 0  w.volume = volume;
    w.raise = cast(float) ((w.volume - volume)/inside);  w.even = cast(float) (push/inside);
    go(w, w.n, (w: *World, y: int, thread: int) {
        for i: y*w.n..(y+1)*w.n-1 { a := w.mask[i];  m := w.climb[i]; w.f1.re[i] = m + (w.f1.re[i]-m+w.raise)*a; w.f1.im[i] = (w.f1.im[i]-w.even)*a; }
    });
    to_waves(w, w.f1);
    go(w, w.n, (w: *World, y: int, thread: int) {
        Waves(w, y, #code { a, b, c, d := split(w.f1, i, j); w.h.re[i] = a; w.h.im[i] = b; w.p.re[i] = c; w.p.im[i] = d; });
    });
    w.account.rim += before - plain_energy(w);
}

// ---- making and measuring ----

// How far out a spot lies, counted so that the wall is at cup_radius all the way round.
reach :: (s: Setup, x: float64, y: float64) -> float64 {
    if !s.sides return sqrt(x*x+y*y);
    far: float64;
    for 0..s.sides-1  far = max(far, x*sin(TAU64*it/s.sides) - y*cos(TAU64*it/s.sides));
    return far;
}

// How high the wall holds the water, seen from the middle in the direction of this spot. Angles count from the middle of wall 0.
rim_height :: (s: Setup, x: float64, y: float64) -> float64 {
    height := s.meniscus;
    angle := atan2(y, x) + TAU64/4;
    for s.rim  height += it.height*cos(it.count*angle);
    return height;
}

tanh :: (x: float64) -> float64 { a := exp(-2*abs(x)); return ifx x < 0 then (a-1)/(1+a) else (1-a)/(1+a); }
sinh :: (x: float64) -> float64 { return (exp(x)-exp(-x))/2; }

wave_speed :: (using s: Setup, k: float64) -> omega: float64, D: float64 {
    D := k*tanh(k*depth);
    return sqrt(D*(GRAVITY + tension*k*k)), D;
}

// How fast a wave dies: friction inside the water, and along the bottom for the long ones.
wear_rate :: (using s: Setup, k: float64) -> float64 {
    omega, D := wave_speed(s, k);
    bottom: float64;
    if k*depth < 20  bottom = k*sqrt(viscosity*omega/2)/sinh(2*k*depth);
    film: float64;
    if skin  film = skin*k*sqrt(viscosity*omega/2)/(2*tanh(k*depth));
    return 2*viscosity*k*k + bottom + film;
}

wave_number :: (s: Setup, hz: float64) -> float64 {     // of a wave with this frequency
    low, high: float64 = 0.1, 1.0e5;
    for 1..80 { mid := (low+high)/2; if wave_speed(s, mid) < TAU64*hz low = mid; else high = mid; }
    return low;
}

make_world :: (setup: Setup) -> *World {
    w := New(World);
    w.setup = setup;
    n := w.n;
    assert((n & (n-1)) == 0 && n >= 16, "n must be a power of two");
    w.cut = ifx w.finest then min(w.finest, n/3) else n/3;
    floats :: (count: int) -> *float { return NewArray(count, float, alignment = 64).data; }
    for f: (**float).[*w.k, *w.D, *w.gamma, *w.e11, *w.e12, *w.e21, *w.e22, *w.mask, *w.climb]  f.* = floats(n*n);
    for f: (*Pair).[*w.h, *w.p, *w.f1, *w.f2, *w.f3, *w.f4, *w.g1, *w.g2, *w.g3, *w.g4, *w.sh, *w.sp, *w.nh, *w.np, *w.th, *w.tp, *w.ah, *w.ap]
        { f.re = floats(n*n); f.im = floats(n*n); }
    w.cos_table = floats(n);  w.sin_table = floats(n);
    for 0..n-1 { a := TAU64*it/n; w.cos_table[it] = xx cos(a); w.sin_table[it] = xx sin(a); }
    w.scratch = NewArray(2*w.threads, *float);
    for * w.scratch  it.* = floats(16*n);
    w.sums = NewArray(w.threads, Sums, alignment = 64);

    for y: 0..n-1  for x: 0..n-1 {
        i := y*n+x;
        a := number(w, x);  b := number(w, y);
        if a*a + b*b > w.cut*w.cut { w.k[i] = -1; continue; }
        k := TAU64/w.size*sqrt(cast(float64) (a*a+b*b));
        if k == 0 { w.e11[i] = 1; w.e22[i] = 1; continue; }
        omega, D := wave_speed(w.setup, k);
        g := wear_rate(w.setup, k);
        decay := exp(-g*w.dt/2);
        c := decay*cos(omega*w.dt/2);  s := decay*sin(omega*w.dt/2);
        w.k[i] = xx k;  w.D[i] = xx D;  w.gamma[i] = xx g;
        w.e11[i] = xx c;  w.e22[i] = xx c;  w.e12[i] = xx (s*D/omega);  w.e21[i] = xx (-s*omega/D);
    }
    for y: 0..n-1  for x: 0..n-1 {
        dx := (x+0.5-n/2)*w.size/n;  dy := (y+0.5-n/2)*w.size/n;
        r := reach(setup, dx, dy);
        w.climb[y*n+x] = xx rim_height(setup, dx, dy);
        w.mask[y*n+x] = xx (0.5 - 0.5*tanh((r-w.cup_radius)/(w.edge*w.size/n)));
    }
    random_seed(w.seed);
    for i: 0..n*n-1 { w.f1.re[i] = xx (w.noise*random_get_within_range(-1, 1)); w.f1.im[i] = 0; }
    if w.cup_radius > 0  for y: 0..n-1  for x: 0..n-1 {      // at rest it climbs the wall in a curve
        dx := (x+0.5-n/2)*w.size/n;  dy := (y+0.5-n/2)*w.size/n;
        w.f1.re[y*n+x] += xx (rim_height(setup, dx, dy)*exp(-max(w.cup_radius-reach(setup, dx, dy), 0.0)*sqrt(GRAVITY/w.tension)));
    }
    to_waves(w, w.f1);
    for y: 0..n-1  Waves(w, y, #code { a, b := split(w.f1, i, j); w.h.re[i] = a; w.h.im[i] = b; });

    if w.threads > 1 {
        w.pool.threads = NewArray(w.threads-1, Thread);
        for * w.pool.threads { thread_init(it, worker); it.data = w; it.index = it_index+1; thread_start(it); }
    }
    if w.cup_radius > 0 hold_rim(w);
    w.account = .{};
    w.account.start = energy(w);
    return w;
}

free_world :: (w: *World) {
    w.pool.quit = true;
    for * w.pool.threads { while !thread_is_done(it) sleep_milliseconds(1); thread_deinit(it); }
    if w.pool.threads.count array_free(w.pool.threads);
    for f: (*float).[w.k, w.D, w.gamma, w.e11, w.e12, w.e21, w.e22, w.mask, w.cos_table, w.sin_table]  free(f);
    for f: Pair.[w.h, w.p, w.f1, w.f2, w.f3, w.f4, w.g1, w.g2, w.g3, w.g4, w.sh, w.sp, w.nh, w.np, w.th, w.tp, w.ah, w.ap]  { free(f.re); free(f.im); }
    for w.scratch  free(it);
    array_free(w.scratch);  array_free(w.sums);
    free(w);
}

// The surface as heights, in f1.re.
surface :: (w: *World) -> *float {
    for y: 0..w.n-1 {
        memset(w.f1.re+y*w.n, 0, w.n*4); memset(w.f1.im+y*w.n, 0, w.n*4);
        Waves(w, y, #code { w.f1.re[i] = w.h.re[i]; w.f1.im[i] = w.h.im[i]; });
    }
    to_space(w, w.f1);
    return w.f1.re;
}

roughness :: (w: *World) -> float64 {      // rms height, m
    s: float64;
    for i: 1..w.n*w.n-1  s += w.h.re[i]*w.h.re[i] + w.h.im[i]*w.h.im[i];
    return sqrt(s);
}

// Which wavelength holds most, and how the net is turned: 1 at 90 degrees means squares, at 60 hexagons.
Net :: struct { wavelength, squares, hexagons, angle: float64; fold: [7] float64; }     // angle: which way a square net points, degrees
measure_net :: (w: *World) -> Net {
    // In a cup only the middle counts, faded out before the climb at the wall.
    height := w.h;
    if w.cup_radius > 0 {
        surface(w);
        for y: 0..w.n-1  for x: 0..w.n-1 {
            dx := (x+0.5-w.n/2)*w.size/w.n;  dy := (y+0.5-w.n/2)*w.size/w.n;
            r := sqrt(dx*dx+dy*dy)/(0.8*w.cup_radius);
            w.f1.re[y*w.n+x] *= ifx r < 1 then cast(float) (0.5+0.5*cos(PI64*r)) else 0;
            w.f1.im[y*w.n+x] = 0;
        }
        to_waves(w, w.f1);
        height = w.f1;
    }
    ring: [1024] float64;
    unit := TAU64/w.size;
    size2 :: (h: Pair, i: int) -> float64 { return cast(float64) (h.re[i]*h.re[i] + h.im[i]*h.im[i]); }
    for i: 1..w.n*w.n-1  if w.k[i] > 0  ring[cast(int) (w.k[i]/unit + 0.5)] += size2(height, i);
    best := ifx w.cup_radius > 0 then cast(int) (w.size/0.012) else 1;
    for best..w.cut  if ring[it] > ring[best] best = it;
    turn: [72] float64;                     // five-degree slices, smoothed
    sum, moment, c4, s4: float64;
    for y: 0..w.n-1  for x: 0..w.n-1 {
        i := y*w.n+x;
        if w.k[i] <= 0 || abs(w.k[i]/unit - best) > max(1.5, 0.15*best) continue;
        e := size2(height, i);
        sum += e;  moment += e*w.k[i];
        a := atan2(cast(float64) number(w, y), cast(float64) number(w, x))/TAU64*72;
        c4 += e*cos(4*a*TAU64/72);  s4 += e*sin(4*a*TAU64/72);
        for s: 0..71 { d := s - a; d -= 72*floor(d/72 + 0.5); turn[s] += e*exp(-d*d/2); }
    }
    mean: float64;
    for turn mean += it/72;
    same, square, hex: float64;
    for 0..71 {
        v := turn[it]-mean;
        same += v*v;  square += v*(turn[(it+18)%72]-mean);  hex += v*(turn[(it+12)%72]-mean);
    }
    r: Net;
    if sum == 0 return r;
    // How evenly the directions repeat 2, 4, 6, 8, 10, 12 times round: 1 is perfect.
    for m: 1..6 { c, q: float64; for turn { c += it*cos(TAU64*it_index*2*m/72); q += it*sin(TAU64*it_index*2*m/72); } r.fold[m] = sqrt(c*c+q*q)/(72*mean)*exp(2*m*m*(TAU64/72)*(TAU64/72)); }
    r.wavelength = TAU64/(moment/sum);  r.squares = square/same;  r.hexagons = hex/same;  r.angle = atan2(s4, c4)/TAU64*90;
    return r;
}

// In a cup: which share of the ripples repeats m times round the centre. Plain rings are left out;
// place 0 holds the height of the rest instead (rms, m).
petals :: (w: *World) -> [25] float64 {
    surface(w);
    n := w.n;  h := w.f1.re;  power: [25] float64;
    TURN :: 256;  RINGS :: 80;
    for ring: 1..RINGS {
        radius := 0.9*w.cup_radius*ring/RINGS;
        c, s: [25] float64;
        for a: 0..TURN-1 {
            angle := TAU64*a/TURN;
            x := radius*cos(angle)/w.size*n + n/2 - 0.5;  y := radius*sin(angle)/w.size*n + n/2 - 0.5;
            x0 := cast(int) x;  y0 := cast(int) y;  fx := x-x0;  fy := y-y0;
            v := (h[y0*n+x0]*(1-fx) + h[y0*n+x0+1]*fx)*(1-fy) + (h[(y0+1)*n+x0]*(1-fx) + h[(y0+1)*n+x0+1]*fx)*fy;
            for m: 0..24 { c[m] += v*cos(m*angle); s[m] += v*sin(m*angle); }
        }
        for m: 0..24  power[m] += radius*(c[m]*c[m]+s[m]*s[m])*(ifx m then 2 else 1);
    }
    total: float64;
    for m: 1..24  total += power[m];
    for m: 1..24  power[m] /= max(total, 1.0e-30);
    power[0] = sqrt(total*2/(TURN*TURN*cast(float64)RINGS*RINGS*0.9*w.cup_radius))*sqrt(cast(float64)RINGS);
    return power;
}
