Simp  :: #import "Simp";
Input :: #import "Input";
#import "Window_Creation";

Mix :: struct { name: string; tones: [] Tone; }        // strengths as shares of the loudest
mixes := Mix.[
    .{"one tone: 108 Hz",                .[.{108, 1, 0}]},
    .{"four tones: 108 135 162 216",     .[.{108, 1, 0}, .{135, 1, 0}, .{162, 1, 0}, .{216, 1, 0}]},
    .{"the video's sound, with 164.33",  .[.{108, 0.43, 0}, .{135, 0.785, 0}, .{162, 0.576, 0}, .{164.33, 0.335, 0}, .{216, 1, 0}]},
    .{"odd ratios: 108 137.3 164.9 221.7", .[.{108, 1, 0}, .{137.3, 1, 0}, .{164.9, 1, 0}, .{221.7, 1, 0}]},
];

run_window :: (first_mix := 0, shot_at: float64 = -1, shot_file := "") {
    W :: 1200; H :: 800;
    window := create_window(W, H, "Shaken water");
    Simp.set_render_target(window, .RIGHT_HANDED);
    font := Simp.get_font_at_size("C:/Windows/Fonts", "consola.ttf", 20);

    s: Setup;  s.size = 0.0601;  s.noise = 2.0e-4;  s.threads = 8;
    mix := first_mix;  loud: float64 = 8;
    paused := false;  frozen := true;       // frozen: one picture every 1/27 s, so the shaking itself stands still
    w: *World;
    restart := true;
    bitmap: Simp.Bitmap;  bitmap.width = xx s.n;  bitmap.height = xx s.n;  bitmap.stride = xx (s.n*4);
    bitmap.format = .RGBA8;  bitmap.data = NewArray(s.n*s.n*4, u8);
    texture: Simp.Texture;

    while true {
        Input.update_window_events();
        for Input.get_window_resizes()  Simp.update_window(it.window);
        for Input.events_this_frame {
            if it.type == .QUIT return;
            if it.type != .KEYBOARD || !it.key_pressed continue;
            if it.key_code == {
                case .ESCAPE;      return;
                case .ARROW_UP;    loud *= 1.1;
                case .ARROW_DOWN;  loud /= 1.1;
                case #char " ";    paused = !paused;
                case #char "F";    frozen = !frozen;
                case #char "R";    restart = true;
                case #char "1"; #through;
                case #char "2"; #through;
                case #char "3"; #through;
                case #char "4";    mix = cast(int) it.key_code - #char "1";
            }
        }
        if restart { if w free_world(w); s.seed += 1; w = make_world(s); restart = false; }
        array_reset_keeping_memory(*w.tones);
        for mixes[mix].tones { t := it; t.strength *= loud; array_add(*w.tones, t); }
        if !paused  for 1..(ifx frozen then 100 else 4) { step(w); if isnan(w.h.re[1]) { restart = true; break; } }

        shade(w, bitmap.data);
        Simp.texture_load_from_bitmap(*texture, *bitmap);
        Simp.clear_render_target(0.06, 0.07, 0.09, 1);
        Simp.set_shader_for_images(*texture);
        Simp.immediate_quad(Vector2.{40, 40}, .{760, 40}, .{760, 760}, .{40, 760});
        Simp.immediate_flush();
        net := measure_net(w);
        text :: (y: int, bright: bool, what: string, args: .. Any) #expand {
            Simp.draw_text(font, 790, y, tprint(what, ..args), ifx bright then Vector4.{0.9, 0.9, 0.92, 1} else .{0.6, 0.6, 0.65, 1});
        }
        text(730, true, "%", mixes[mix].name);
        text(700, true, "loudest tone %g", d(loud/GRAVITY));
        text(660, true, "% s", d(w.time));
        text(632, true, "ripple height % mm", d(roughness(w)*1000, 4));
        text(604, true, "wavelength    % mm", d(net.wavelength*1000));
        text(576, true, "square  %", d(net.squares));
        text(548, true, "hexagon %", d(net.hexagons));
        text(180, false, "water % mm wide", d(w.size*1000, 0));
        text(140, false, "1 one tone    2 four tones");
        text(112, false, "3 the video   4 odd ratios");
        text(84,  false, "up/down loudness  R restart");
        text(56,  false, "F frozen/slow  space pause");
        Simp.swap_buffers(window);
        if shot_at >= 0 && w.time >= shot_at {
            shot := Simp.pixel_read_end(Simp.pixel_read_begin(null, .RGBA8));
            ok := stbi_write_png(to_c_string(shot_file), shot.width, shot.height, 4, shot.data.data, shot.width*4);
            print("%: %\n", shot_file, ok);
            return;
        }
        reset_temporary_storage();
    }
}
