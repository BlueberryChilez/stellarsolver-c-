#include "poa_astrometry_solver.h"
#include "astro_general_cacl.h"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#include <psapi.h>
#include <tlhelp32.h>
#else
#define DWORD unsigned int
#endif

namespace
{
std::filesystem::path project_dir()
{
#ifdef PROJECT_CMAKE_DIR
    return std::filesystem::path(PROJECT_CMAKE_DIR);
#else
    return std::filesystem::current_path();
#endif
}

void print_solve_result(const POAAstrometrySolver::SolveResult &result)
{
    std::cout << std::fixed << std::setprecision(12);
    std::cout << "  selected_stars_num: " << result.selected_stars_num << '\n';
    std::cout << "  match_quads_num:    " << result.match_quads_num << '\n';
    std::cout << "  CRPIX1:             " << result.CRPIX1 << '\n';
    std::cout << "  CRPIX2:             " << result.CRPIX2 << '\n';
    std::cout << "  CRVAL1:             " << result.CRVAL1 << '\n';
    std::cout << "  CRVAL2:             " << result.CRVAL2 << '\n';
    std::cout << "  CDELT1:             " << result.CDELT1 << '\n';
    std::cout << "  CDELT2:             " << result.CDELT2 << '\n';
    std::cout << "  CROTA1:             " << result.CROTA1 << '\n';
    std::cout << "  CROTA2:             " << result.CROTA2 << '\n';
    std::cout << "  SECPIX1:            " << result.SECPIX1 << '\n';
    std::cout << "  SECPIX2:            " << result.SECPIX2 << '\n';
    std::cout << "  CD1_1:              " << result.CD1_1 << '\n';
    std::cout << "  CD1_2:              " << result.CD1_2 << '\n';
    std::cout << "  CD2_1:              " << result.CD2_1 << '\n';
    std::cout << "  CD2_2:              " << result.CD2_2 << '\n';
}

int parse_iterations(int argc, char *argv[])
{
    for(int i = 1; i < argc; ++i)
    {
        const std::string argument = argv[i];
        if(argument == "--iterations" && i + 1 < argc)
        {
            const int iterations = std::stoi(argv[++i]);
            if(iterations <= 0)
                throw std::invalid_argument("--iterations must be greater than zero");
            return iterations;
        }
    }
    return 1;
}

bool has_argument(int argc, char *argv[], const std::string &expected)
{
    for(int i = 1; i < argc; ++i)
    {
        if(argv[i] == expected)
            return true;
    }
    return false;
}

double private_memory_mb()
{
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS_EX counters {};
    if(GetProcessMemoryInfo(GetCurrentProcess(),
                            reinterpret_cast<PROCESS_MEMORY_COUNTERS *>(&counters),
                            sizeof(counters)))
    {
        return static_cast<double>(counters.PrivateUsage) / (1024.0 * 1024.0);
    }
#endif
    return 0.0;
}

double heap_busy_mb()
{
#ifdef _WIN32
    const DWORD heapCount = GetProcessHeaps(0, nullptr);
    if(heapCount == 0)
        return 0.0;

    std::vector<HANDLE> heaps(heapCount);
    const DWORD actualCount = GetProcessHeaps(heapCount, heaps.data());
    size_t busyBytes = 0;
    for(DWORD i = 0; i < actualCount; ++i)
    {
        PROCESS_HEAP_ENTRY entry {};
        if(!HeapLock(heaps[i]))
            continue;
        while(HeapWalk(heaps[i], &entry))
        {
            if((entry.wFlags & PROCESS_HEAP_ENTRY_BUSY) != 0)
                busyBytes += entry.cbData;
        }
        HeapUnlock(heaps[i]);
    }
    return static_cast<double>(busyBytes) / (1024.0 * 1024.0);
#else
    return 0.0;
#endif
}

DWORD process_handle_count()
{
#ifdef _WIN32
    DWORD count = 0;
    GetProcessHandleCount(GetCurrentProcess(), &count);
    return count;
#else
    return 0;
#endif
}

DWORD process_thread_count()
{
#ifdef _WIN32
    DWORD count = 0;
    const DWORD processId = GetCurrentProcessId();
    const HANDLE snapshot = CreateToolhelp32Snapshot(TH32CS_SNAPTHREAD, 0);
    if(snapshot == INVALID_HANDLE_VALUE)
        return 0;

    THREADENTRY32 entry {};
    entry.dwSize = sizeof(entry);
    if(Thread32First(snapshot, &entry))
    {
        do
        {
            if(entry.th32OwnerProcessID == processId)
                ++count;
        } while(Thread32Next(snapshot, &entry));
    }
    CloseHandle(snapshot);
    return count;
#else
    return 0;
#endif
}
}

int main(int argc, char *argv[])
{
    int iterations = 1;
    const bool noMemoryStats = has_argument(argc, argv, "--no-memory-stats");
    try
    {
        iterations = parse_iterations(argc, argv);
    }
    catch(const std::exception &error)
    {
        std::cerr << "Argument error: " << error.what() << '\n';
        return 2;
    }

    const auto root = project_dir();
    const auto indexDir = root / "index_files" / "astrometry";
    const std::vector<std::filesystem::path> imagePaths = {
        //root / "test_images2" / "solvedBaseA.fits",
        //root / "test_images2" / "solvedBaseB.fits",
        //root / "test_images2" / "subAdjust1.fits",
        root / "test_images2" / "testImage.fits",
    };

    std::cout << "Project dir: " << root.string() << '\n';
    std::cout << "Index dir:   " << indexDir.string() << "\n\n";

    POAAstrometrySolver solver;

    // 设置solver的配置, 分为 盲解 和 已知fov和 pixel scale
    // auto options = solver.get_solve_options(); // 获取现在的配置
    // 1. 盲解(默认的配置)
    // options.keep_stars = 100; //
    // options.initial_keep = 5000; // 当板解失败时, 增大这两个值, 短曝光图像(星少)可以设置3000, 长曝光图像(星多)可以设置10000
    // options.use_multi_thread = false;// 不使用多线程板解图像. 默认配置
    // 纯盲解的时候(连fov范围都不设置), 这个要设置为true
    // options.load_indexes_in_parallel = true; // 如果设置false, 板解速度变慢, 如果板解失败了, 可以把这个设置false
    //如果是纯盲解, 连fov范围都不设置, windows下 load_indexes_in_parallel 设置true, linux下对此参数不敏感, 可以设置false

    // options.threshold_bg_multiple = 2.0; //这个不要设置, 使用默认值就可以

    // 2.已知fov和 pixel scale
    // options.keep_stars = 80; // 设置适当地设置小一点, 以增加板解速度
    // options.initial_keep = 5000; //根据曝光情况来设置
    // options.use_multi_thread = false;// 不使用多线程板解图像. 默认配置
    // options.load_indexes_in_parallel = false; //这个一定要设置false


    // solver.set_solve_options(options); //设置更改后的配置


    solver.set_db_path(indexDir.string());

    bool is_blind_solve = true;
    if(!is_blind_solve)
    {
        std::cout << "--------->FOV solving: " << '\n';

        int image_width_pix = 6252;
        int image_height_pix = 4176;
        double pix_size_um = 3.76;

        double focal_length_mm = 550; //400, testImage.fits 改成550

        FOVResult fov = computeFOV(focal_length_mm, pix_size_um, image_width_pix, image_height_pix);

        solver.set_index_filter_by_fov(fov.fovWidth * 60.0, fov.fovHeight * 60.0); // 确定使用哪些索引文件

        const double scaleTolerance = 0.15;
        const double scaleLow = fov.pixelScale * (1.0 - scaleTolerance);
        const double scaleHigh = fov.pixelScale * (1.0 + scaleTolerance);
        solver.set_search_scale(scaleLow, scaleHigh, POAAstrometrySolver::ScaleUnit::ArcsecPerPixel); // 最重要的是这个, 一定要设置
        auto options = solver.get_solve_options();
        options.keep_stars = 80;
        options.use_multi_thread = false; // 要设置false, 默认也是false
        options.load_indexes_in_parallel = false; // 一定要设置false
        solver.set_solve_options(options);

        std::cout << std::fixed << std::setprecision(6);
        std::cout << "Computed FOV width_deg:     " << fov.fovWidth << '\n';
        std::cout << "Computed FOV height_deg:    " << fov.fovHeight << '\n';
        std::cout << "Computed pixel_scale:       " << fov.pixelScale << " arcsec/pixel\n";
        std::cout << "Search scale constraint:    " << scaleLow << " - " << scaleHigh
                  << " arcsec/pixel\n";

        std::cout << "Index skymark constraint:   "
                  << std::min(fov.fovWidth, fov.fovHeight) * 60.0 * 0.10 << " - "
                  << std::max(fov.fovWidth, fov.fovHeight) * 60.0
                  << " arcmin\n";
    }
    else
    {
        std::cout << "--------->blind solving: " << '\n';
        solver.set_index_filter_by_fov(5 * 60.0, 8 * 60.0); // 设置一个fov范围, *60 换算成角分,逻辑是最小值的0.1, 最大值的1.0,也就是加载[36, 480]角分的index files
        auto options = solver.get_solve_options();
        options.use_multi_thread = false; // 如果设置了fov, 这一个也设置false
        options.load_indexes_in_parallel = false; //如果设置了fov范围, 这个要设置
        solver.set_solve_options(options); // 其他的则使用默认值
    }

    std::cout << "Solver threading:           "
              << (solver.get_solve_options().use_multi_thread ? "multi" : "single") << '\n';


    const auto &selectedIndexFiles = solver.get_selected_index_files();
    std::cout << "Selected index files:       " << selectedIndexFiles.size() << '\n';
    for(const auto &indexFile : selectedIndexFiles)
        std::cout << "  " << std::filesystem::path(indexFile).filename().string() << '\n';
    std::cout << '\n';

    const double initialPrivateMemoryMb = private_memory_mb();
    double totalMs = 0.0;
    int failedSolves = 0;
    for(int iteration = 0; iteration < iterations; ++iteration)
    {
        double iterationMs = 0.0;
        std::cout << "Iteration " << (iteration + 1) << "/" << iterations << '\n';
        for(size_t i = 0; i < imagePaths.size(); ++i)
        {
            const auto &imagePath = imagePaths[i];
            std::cout << "[" << (i + 1) << "/" << imagePaths.size() << "] "
                      << imagePath.filename().string() << '\n';

            POAAstrometrySolver::imageWcs wcs;
            const auto begin = std::chrono::steady_clock::now();
            const bool solved = solver.SolveImage(imagePath.string(), wcs);
            const auto end = std::chrono::steady_clock::now();

            const double elapsedMs =
                std::chrono::duration<double, std::milli>(end - begin).count();
            iterationMs += elapsedMs;
            totalMs += elapsedMs;

            std::cout << std::fixed << std::setprecision(3);
            std::cout << "  solved: " << (solved ? "true" : "false") << '\n';
            std::cout << "  time_ms: " << elapsedMs << '\n';

            if(solved && iteration == 0)
            {
                const auto result = solver.GetSloverWcsResult(wcs);
                print_solve_result(result);
            }
            else if(!solved)
            {
                ++failedSolves;
            }
            std::cout << '\n';
        }

        std::cout << std::fixed << std::setprecision(3);
        std::cout << "Iteration time_ms: " << iterationMs << '\n';
        if(!noMemoryStats)
        {
            std::cout << "Private memory_mb: " << private_memory_mb() << '\n';
            std::cout << "Heap busy_mb: " << heap_busy_mb() << '\n';
            std::cout << "Process handles: " << process_handle_count() << '\n';
            std::cout << "Process threads: " << process_thread_count() << "\n\n";
        }
        else
        {
            std::cout << '\n';
        }
    }

    const double finalPrivateMemoryMb = private_memory_mb();
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "Total time_ms: " << totalMs << '\n';
    std::cout << "Private memory delta_mb: "
              << (finalPrivateMemoryMb - initialPrivateMemoryMb) << '\n';
    return failedSolves == 0 ? 0 : 1;
}
