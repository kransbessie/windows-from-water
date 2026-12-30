// jai build.jai     makes cup.exe, optimized, using this machine's vector instructions
#import "Basic";
#import "Compiler";

#run {
    w := compiler_create_workspace("cup");
    o := get_build_options(w);
    o.output_type = .EXECUTABLE;
    o.output_executable_name = "cup";
    o.output_path = #filepath;
    set_optimization(*o, .VERY_OPTIMIZED);     // the only level that vectorises loops
    o.llvm_options.target_system_cpu = "x86-64-v3";
    o.llvm_options.target_system_features = "+avx2,+fma";
    set_build_options(o, w);
    add_build_file(tprint("%main.jai", #filepath), w);
    set_build_options_dc(.{do_output = false});
}
