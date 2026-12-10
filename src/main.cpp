/**
 * @file main.cpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2022-07-25
 *
 * @copyright Copyright (c) 2022
 *
 */

#include <atomic>
#include <csignal>
#include <filesystem>
#include <format>
#include <ios>
#include <print>

#include <CLI/CLI.hpp>

#include "CLI/CLI.hpp"
#include "benchmark.hpp"
#include "config/config.hpp"
#include "infra/status.hpp"
#include "math/precision.hpp"
#include "particle_motion.hpp"

using namespace sbody;
using namespace std;

void registerParticleMotion(CLI::App &app, RuntimeConfig &config) {
    app.add_option("-m,--mass", config.mass_, "mass of the source (M_sun)")->check(CLI::PositiveNumber)->capture_default_str();
    app.add_option("-n,--metric", config.metric_name_, "Post-Newtonian/Schwarzschild/Kerr/KerrTaubNUT")->capture_default_str();
    app.add_option("-s,--spin", config.metric_params_.spin_, "spin of the source")->capture_default_str();
    app.add_option("-l,--nut", config.metric_params_.NUT_, "NUT charge of the source")->capture_default_str();
    app.add_option("-R,--sa", config.kepler_[0], "semimajor axis of the star (mpc)")->capture_default_str();
    app.add_option("-E,--ec", config.kepler_[1], "eccentricity of the star")->capture_default_str();
    app.add_option("-I,--in", config.kepler_[2], "inclination of the star (deg)")->capture_default_str();
    app.add_option("-o,--pe", config.kepler_[3], "position angle of periapsis of the star (deg)")->capture_default_str();
    app.add_option("-O,--an", config.kepler_[4], "ascending node of the star (deg)")->capture_default_str();
    app.add_option("-T,--ta", config.kepler_[5], "true anomaly of the star (deg)")->capture_default_str();
    app.add_option("-t,--time", config.t_final_, "time limit (s)")->capture_default_str();
    app.add_option("-k,--rec", config.t_step_number_, "record number")->check(CLI::PositiveNumber)->capture_default_str();
    app.add_option("-c,--tcal", config.t_calculation_, "real time limit of calculation (s)")->capture_default_str();
    app.add_option("-a,--abs", config.absolute_accuracy_, "absolute accuracy")->capture_default_str();
    app.add_option("-r,--rel", config.relative_accuracy_, "relative accuracy")->capture_default_str();
    app.add_option("-i,--inc", config.observer_inclination_, "inclination of the BH")->capture_default_str();
    app.add_option("-e,--eps", config.observer_rotation_, "epsilon of the BH")->capture_default_str();
    app.add_option("-d,--dir", config.output_dir_, "storage folder")->capture_default_str();
    app.add_option("-f,--format", config.output_format_, "storage format (NumPy, CSV, or None)")->capture_default_str();
    app.add_flag("-b,--pbar", config.progress_bar_, "display progress bar");
}

// void registerShadow(CLI::App &app, RuntimeConfig &config) { // TODO:
// }

CLI::App *registerBenchmarks(CLI::App &app, size_t &thread_num) {
    auto benchmark = app.add_subcommand("benchmark", "run benchmark");
    benchmark->require_subcommand(1);
    benchmark->add_subcommand("serial");
    auto parallel_benchmark = benchmark->add_subcommand("parallel");
    parallel_benchmark->add_option("-t,--threads", thread_num, "number of threads (0 = auto)")
        ->check(CLI::NonNegativeNumber)
        ->capture_default_str();
    return benchmark;
}

int main(int argc, char *argv[]) {
    CLI::App main_cli{"A relativistic ray tracing program."};
    main_cli.set_version_flag("-V,--version", format("SBody {} ({})\n\nC++: {}\nCompiler: {} {}\nCMake: {}\nBoost: {}",
                                                     SBODY_VERSION, PRECISION_NAME, SBODY_CPP_STANDARD, SBODY_COMPILER_ID,
                                                     SBODY_COMPILER_VERSION, SBODY_CMAKE_VERSION, SBODY_BOOST_VERSION));
    RuntimeConfig runtime_cfg;
    registerParticleMotion(main_cli, runtime_cfg);
    size_t thread_num = 0;
    const auto *benchmark = registerBenchmarks(main_cli, thread_num);
    main_cli.footer("SUPPORT:\n  https://github.com/tai-zhou/SBody");
    main_cli.get_formatter()->enable_footer_formatting(false);
    // CLI11_PARSE(main_cli, argc, argv);
    try {
        main_cli.parse(argc, argv);
    } catch (const CLI::ParseError &e) {
        return main_cli.exit(e);
    }
    if (argc == 1) {
        cout << main_cli.help();
        return 0;
    }
    const bool run_benchmark = benchmark->parsed();
    if (!run_benchmark && runtime_cfg.validate() == false) {
        print(stderr, "Invalid configuration!\n");
        return 1;
    }
    static atomic_flag interrupt_requested{};
    signal(SIGINT, [](int) noexcept { interrupt_requested.test_and_set(memory_order_relaxed); });
    try {
        int status;
        if (run_benchmark) {
            status = benchmark->got_subcommand("parallel") ? parallelBenchmark(thread_num, interrupt_requested)
                                                           : serialBenchmark(interrupt_requested);
        } else {
            status = particleMotion<real_t>(runtime_cfg, interrupt_requested);
        }
        if (status == INTERRUPTED_EXIT_CODE) {
            println(stderr, "\r\033[KSBody interrupted.");
        }
        return status;
    } catch (const filesystem::filesystem_error &e) {
        println(stderr, "{}", e.what());
    } catch (const ios_base::failure &e) {
        println(stderr, "{}", e.what());
    }
    return StatusCode::INPUT_OUTPUT_ERROR;
}
