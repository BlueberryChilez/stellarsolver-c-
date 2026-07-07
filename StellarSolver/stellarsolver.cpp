/*  StellarSolver, StellarSolver Internal Library developed by Robert Lancaster, 2020

    This application is free software; you can redistribute it and/or
    modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation; either
    version 2 of the License, or (at your option) any later version.
*/
//#include <QtCore/qiodevice.h>
//#include <QApplication>
//#include <QSettings>
#if defined(__APPLE__)
#include <sys/sysctl.h>
#elif defined(_WIN32)
#include "windows.h"
#else //Linux
#endif

#include "stellarsolver.h"
#include "extractorsolver.h"
#include "internalextractorsolver.h"

#include <algorithm>
#include <array>
#include <future>
#include <chrono>
#include <cstdint>   // int64_t
#include <cstring>   // memset
#include <fstream>   // std::ifstream（核心：解决报错）
#include <string>    // std::string
#include <sstream>   // std::istringstream
#include <iostream>  // 可选：用于调试输出
#include <filesystem>
namespace fs = std::filesystem;

namespace
{
struct SkymarkDiameterRange
{
    double lowArcmin;
    double highArcmin;
};

constexpr int INDEX_FILES_NUM = 20;

// Each entry has the same index as its skymark range below.
constexpr std::array<const char *, INDEX_FILES_NUM> AllIndexFilesName = {{
    "5200",
    "5201",
    "5202",
    "5203",
    "5204",
    "5205",
    "5206",
    "4107",
    "4108",
    "4109",
    "4110",
    "4111",
    "4112",
    "4113",
    "4114",
    "4115",
    "4116",
    "4117",
    "4118",
    "4119",
}};

constexpr std::array<SkymarkDiameterRange, INDEX_FILES_NUM> kSkymarkDiameterRanges = {{
    {2.0, 2.8},
    {2.8, 4.0},
    {4.0, 5.6},
    {5.6, 8.0},
    {8.0, 11.0},
    {11.0, 16.0},
    {16.0, 22.0},
    {22.0, 30.0},
    {30.0, 42.0},
    {42.0, 60.0},
    {60.0, 85.0},
    {85.0, 120.0},
    {120.0, 170.0},
    {170.0, 240.0},
    {240.0, 340.0},
    {340.0, 480.0},
    {480.0, 680.0},
    {680.0, 1000.0},
    {1000.0, 1400.0},
    {1400.0, 2000.0},
}};

void appendIndexFileIfPresent(std::vector<std::string> &indexFileList,
                              const fs::path &path)
{
    if(fs::is_regular_file(path))
        indexFileList.push_back(fs::absolute(path).string());
}

void appendIndexSeriesFiles(std::vector<std::string> &indexFileList,
                            const fs::path &directory,
                            size_t indexPosition)
{
    const std::string seriesName = AllIndexFilesName[indexPosition];
    const bool isPartitioned5200Series = seriesName.rfind("52", 0) == 0;

    if(isPartitioned5200Series)
    {
        for(int healpix = 0; healpix < 48; ++healpix)
        {
            std::ostringstream fileBase;
            fileBase << "index-" << seriesName << "-"
                     << std::setw(2) << std::setfill('0') << healpix;
            appendIndexFileIfPresent(indexFileList, directory / (fileBase.str() + ".fits"));
            appendIndexFileIfPresent(indexFileList, directory / (fileBase.str() + ".fit"));
        }
        return;
    }

    const std::string fileBase = "index-" + seriesName;
    appendIndexFileIfPresent(indexFileList, directory / (fileBase + ".fits"));
    appendIndexFileIfPresent(indexFileList, directory / (fileBase + ".fit"));
}
}

#ifdef _WIN32
#include <windows.h>
#include <psapi.h>
void printProcessMemory(const std::string& tagText = "")
{
    PROCESS_MEMORY_COUNTERS_EX pmc;
    BOOL ret = GetProcessMemoryInfo(
        GetCurrentProcess(),
        (PROCESS_MEMORY_COUNTERS*)&pmc,
        sizeof(pmc)
        );

    if (!ret)
        return;

    SIZE_T physicalMemMB = pmc.WorkingSetSize / 1024 / 1024;
    SIZE_T privateMemMB = pmc.PrivateUsage / 1024 / 1024;

    std::cout << "========================================" << std::endl;
    std::cout << "[" << tagText << "]" << std::endl;
    std::cout << "physical memory: " << physicalMemMB << "MB" << std::endl;
    std::cout << "Private memory: " << privateMemMB << " MB (Leakage, look at this.)" << std::endl;
    std::cout << "========================================" << std::endl;
}
#endif

using namespace SSolver;

StellarSolver::StellarSolver()
{
    registerMetaTypes();
}

StellarSolver::StellarSolver(const FITSImage::Statistic &imagestats, uint8_t const *imageBuffer)
{
    registerMetaTypes();
    loadNewImageBuffer(imagestats, imageBuffer);
}

StellarSolver::StellarSolver(ProcessType type, const FITSImage::Statistic &imagestats, const uint8_t *imageBuffer)
{
    registerMetaTypes();
    m_ProcessType = type;
    loadNewImageBuffer(imagestats, imageBuffer);
}

StellarSolver::~StellarSolver()
{
    abortAndWait();

    for(auto &solver : parallelSolvers){
        if(solver != nullptr){
            solver->clearFinishedCallback();
            delete solver;
        }
    }
    parallelSolvers.clear();
    m_ExtractorSolver.reset();
}

void StellarSolver::registerMetaTypes()
{
//    qRegisterMetaType<SolverType>("SolverType");
//    qRegisterMetaType<ProcessType>("ProcessType");
//    qRegisterMetaType<ExtractorType>("ExtractorType");
}

bool StellarSolver::loadNewImageBuffer(const FITSImage::Statistic &imagestats, uint8_t const *imageBuffer)
{
    if(m_isRunning || parallelSolversAreRunning())
        return false;

    if(imageBuffer == nullptr){
       std::cout<<"imageBuffer == nullptr"<<std::endl;
        return false;
    }

    //std::cout << "imageBuffer: " << (void*)imageBuffer << std::endl; //关键打印
    m_ImageBuffer = imageBuffer;
    //std::cout << "m_ImageBuffer: " << (void*)m_ImageBuffer << std::endl; //关键打印
    m_Statistics = imagestats;
    m_Subframe = SSolver::Rect(0, 0, m_Statistics.width, m_Statistics.height);

    //information that should be reset since it was about the last image
    m_HasExtracted = false;
    m_HasSolved = false;
    m_HasFailed = false;
    hasWCS = false;
    m_isRunning = false;
    m_UsePosition = false;
    m_SearchRA = HUGE_VAL;
    m_SearchDE = HUGE_VAL;
    m_UseScale = false;
    m_ScaleHigh = 0;
    m_ScaleLow = 0;
    for(auto solver : parallelSolvers){
        if(solver != nullptr){
            solver->clearFinishedCallback();
            delete solver;
        }
    }
    parallelSolvers.clear();
    m_ExtractorSolver.reset();
    m_ParallelSolversFinishedCount = 0;
    background = {};
    m_ExtractorStars.clear();
    m_SolverStars.clear();
    numStars = 0;
    matchQuadsFound = 0;
    solution = {};
    solutionIndexNumber = -1;
    solutionHealpix = -1;

    return true;
}

ExtractorSolver* StellarSolver::createExtractorSolver()
{
    ExtractorSolver *solver;
    solver = new InternalExtractorSolver(m_ProcessType, m_ExtractorType, m_SolverType, m_Statistics, m_ImageBuffer);


    if(useSubframe)
        solver->setUseSubframe(m_Subframe);
    solver->m_ColorChannel = m_ColorChannel;
    solver->m_LogToFile = m_LogToFile;
    solver->m_LogFileName = m_LogFileName;
    solver->m_AstrometryLogLevel = m_AstrometryLogLevel;
    solver->m_SSLogLevel = m_SSLogLevel;
    solver->m_BasePath = m_BasePath;
    solver->m_ActiveParameters = params;
    solver->convFilter = convFilter;
    solver->indexFolderPaths = indexFolderPaths;
    solver->indexFiles = m_IndexFilePaths;
    if(m_UseScale)
        solver->setSearchScale(m_ScaleLow, m_ScaleHigh, m_ScaleUnit);
    if(m_UsePosition)
        solver->setSearchPositionInDegrees(m_SearchRA, m_SearchDE);

    return solver;
}

ExternalProgramPaths StellarSolver::getDefaultExternalPaths(ComputerSystemType system)
{
    printf("getDefaultExternalPaths");
    ExternalProgramPaths path;
    return path;//ExternalExtractorSolver::getDefaultExternalPaths(system);
};

ExternalProgramPaths StellarSolver::getDefaultExternalPaths()
{
#if defined(Q_OS_MACOS)
    return getDefaultExternalPaths(MAC_HOMEBREW);
#elif defined(Q_OS_LINUX)
    return getDefaultExternalPaths(LINUX_DEFAULT);
#else //Windows
    return getDefaultExternalPaths(WIN_ANSVR);
#endif
}

std::vector<std::string> StellarSolver::getIndexFiles(const std::vector<std::string>& directoryList, int indexToUse = -1, int healpixToUse = -1)
{
    std::vector<std::string> indexFileList;

    // 遍历传入的目录列表
    for (const auto& currentPath : directoryList)
    {
        // 检查目录是否存在
        fs::path dirPath(currentPath);
        if (!fs::is_directory(dirPath))
        {
            continue; // 目录不存在，跳过
        }

        std::vector<std::string> dirIndexFiles;
        if (indexToUse < 0)
        {
            // 逻辑1：查找目录下所有 .fits/.fit 文件
            // 遍历目录，筛选后缀为 .fits 或 .fit 的文件
            for (const auto& entry : fs::directory_iterator(dirPath))
            {
                if (entry.is_regular_file()) // 仅处理普通文件
                {
                    std::string ext = entry.path().extension().string();
                    // 统一转为小写，避免大小写问题（如 .FITS/.FIT）
                    std::transform(ext.begin(), ext.end(), ext.begin(), ::tolower);
                    if (ext == ".fits" || ext == ".fit")
                    {
                        dirIndexFiles.push_back(entry.path().filename().string());
                    }
                }
            }
        }
        else
        {
            // 逻辑2：查找指定 index/healpix 的索引文件
            std::string name1, name2;
            if (healpixToUse >= 0)
            {
                // 精确匹配：index-{indexToUse}-{healpixToUse(两位补0)}.fits/.fit
                // 格式化 healpix 为两位数字（补0），如 healpix=5 → "05"
                std::ostringstream oss;
                oss << "index-" << indexToUse << "-" << std::setw(2) << std::setfill('0') << healpixToUse;
                std::string baseName = oss.str();
                name1 = baseName + ".fits";
                name2 = baseName + ".fit";

                // 检查文件是否存在并添加
                fs::path file1 = dirPath / name1;
                if (fs::is_regular_file(file1))
                {
                    dirIndexFiles.push_back(name1);
                }
                fs::path file2 = dirPath / name2;
                if (fs::is_regular_file(file2))
                {
                    dirIndexFiles.push_back(name2);
                }
            }
            else
            {
                // 通配符匹配：index-{indexToUse}*.fits/.fit
                std::string pattern = "index-" + std::to_string(indexToUse);
                // 遍历目录，筛选文件名以 pattern 开头、后缀为 .fits/.fit 的文件
                for (const auto& entry : fs::directory_iterator(dirPath))
                {
                    if (entry.is_regular_file())
                    {
                        std::string fileName = entry.path().filename().string();
                        std::string ext = entry.path().extension().string();
                        std::transform(ext.begin(), ext.end(), ext.begin(), ::tolower);

                        // 检查文件名前缀 + 后缀
                        if ((ext == ".fits" || ext == ".fit") &&
                            fileName.substr(0, pattern.length()) == pattern)
                        {
                            dirIndexFiles.push_back(fileName);
                        }
                    }
                }
            }
        }

        // 将找到的文件拼接为绝对路径，加入最终列表
        for (const auto& fileName : dirIndexFiles)
        {
            fs::path absolutePath = dirPath / fileName;
            indexFileList.push_back(absolutePath.string());
        }
    }

    return indexFileList;
}

std::vector<std::string> StellarSolver::getIndexFilesForSkymarkRange(
    const std::vector<std::string> &directoryList,
    double skymarkDiameterLowArcmin,
    double skymarkDiameterHighArcmin)
{
    std::vector<std::string> indexFileList;
    if(skymarkDiameterLowArcmin <= 0.0 ||
       skymarkDiameterHighArcmin < skymarkDiameterLowArcmin)
    {
        return indexFileList;
    }

    std::array<bool, INDEX_FILES_NUM> selectedIndexes {};
    for(size_t i = 0; i < kSkymarkDiameterRanges.size(); ++i)
    {
        const auto &indexRange = kSkymarkDiameterRanges[i];
        selectedIndexes[i] =
            skymarkDiameterLowArcmin <= indexRange.highArcmin &&
            skymarkDiameterHighArcmin >= indexRange.lowArcmin;
    }

    for(const auto &currentPath : directoryList)
    {
        const fs::path dirPath(currentPath);
        if(!fs::is_directory(dirPath))
            continue;

        for(size_t i = 0; i < selectedIndexes.size(); ++i)
        {
            if(!selectedIndexes[i])
                continue;
            appendIndexSeriesFiles(indexFileList, dirPath, i);
        }
    }

    std::sort(indexFileList.begin(), indexFileList.end());
    indexFileList.erase(std::unique(indexFileList.begin(), indexFileList.end()),
                        indexFileList.end());
    return indexFileList;
}

bool StellarSolver::extract(bool calculateHFR, SSolver::Rect frame)
{
    m_ProcessType = calculateHFR ? EXTRACT_WITH_HFR : EXTRACT;
    useSubframe = !frame.isNull() && frame.isValid();
    if (useSubframe)
        m_Subframe = frame;

    start();

    return m_HasExtracted;
}

bool StellarSolver::solve()
{
    m_ProcessType = SOLVE;
    start();
    //std::cout<<"solver end"<<std::endl;
//    if (!m_thread.joinable()) {
//            m_thread = std::thread(&StellarSolver::start, this);
//            m_thread.join();
//        }

//    // This loop will wait syncrounously for the finished signal that the solving is done
//    QEventLoop loop;
//    connect(this, &StellarSolver::finished, &loop, &QEventLoop::quit);
//    start();
//    loop.exec(QEventLoop::ExcludeUserInputEvents);

    return m_HasSolved;
}

void StellarSolver::start()
{
    if(checkParameters() == false)
    {
        //emit logOutput("There is an issue with your parameters. Terminating the process.");
        m_isRunning = false;
        m_HasFailed = true;
        return;
    }


    //This is necessary before starting up so that the correct convolution filter gets passed to the ExtractorSolver
    updateConvolutionFilter();
    m_ExtractorSolver.reset(createExtractorSolver());
    m_isRunning = true;
    m_HasFailed = false;
    if(m_ProcessType == EXTRACT || m_ProcessType == EXTRACT_WITH_HFR)
    {
        m_ExtractorStars.clear();
        m_HasExtracted = false;
    }
    else
    {
        m_SolverStars.clear();
        run_futures.clear();
        m_HasSolved = false;
        hasWCS = false;
    }

    //These are the solvers that support parallelization, ASTAP and the online ones do not
    if(params.multiAlgorithm != NOT_MULTI && m_ProcessType == SOLVE && (m_SolverType == SOLVER_STELLARSOLVER
            || m_SolverType == SOLVER_LOCALASTROMETRY))
    {
        //Note that it is good to do the Star Extraction before parallelization because it doesn't make sense to repeat this step in all the threads, especially since SEP is now also parallelized in StellarSolver.
        if(m_ExtractorType != EXTRACTOR_BUILTIN)
        {
            //auto start = std::chrono::high_resolution_clock::now();
            m_ExtractorSolver->extract();
            //auto end = std::chrono::high_resolution_clock::now();
            // 计算耗时（毫秒）
            //auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
            //std::cout << "extract:" << duration.count() << "ms" << std::endl;

            if(m_ExtractorSolver->getNumStarsFound() == 0)
            {
                //emit logOutput("No stars were found, so the image cannot be solved");
                m_isRunning = false;
                m_HasFailed = true;
                return;
            }
        }
        parallelSolve();
    }
    else
    {
        //connect(m_ExtractorSolver.get(), &ExtractorSolver::finished, this, &StellarSolver::processFinished);
        //m_ExtractorSolver->start();
        //m_ExtractorSolver->setFinishedCallback(std::bind(&StellarSolver::processFinished, this, std::placeholders::_1));

        m_ExtractorSolver->setFinishedCallback([this](int code, ExtractorSolver* solver) { // 捕获 this，接收两个参数
            this->processFinished(code); // 调用类成员函数，忽略 solver 参数
            // 若 processFinished 是全局函数，直接写 processFinished(code) 即可
        });

        m_ExtractorSolver->runImpl();
    }

}

bool StellarSolver::checkParameters()
{
    if(m_ImageBuffer == nullptr)
    {
        //emit logOutput("The image buffer is not loaded, please load an image before processing it.");
        return false;
    }

    if(m_ProcessType == SOLVE && m_SolverType == SOLVER_WATNEYASTROMETRY && (m_Statistics.dataType == SEP_TFLOAT || m_Statistics.dataType == SEP_TDOUBLE))
    {
        //emit logOutput("The Watney Solver cannot solve floating point images.");
        return false;
    }

    if(m_SolverType == SOLVER_ASTAP && m_ExtractorType != EXTRACTOR_BUILTIN)
    {
        if(m_SSLogLevel != LOG_OFF)
            //emit logOutput("ASTAP no longer supports alternative star extraction methods.  Changing to built-in star extraction.");
        m_ExtractorType = EXTRACTOR_BUILTIN;
    }

    if(params.multiAlgorithm != NOT_MULTI && m_SolverType == SOLVER_ASTAP && m_ProcessType == SOLVE)
    {
        if(m_SSLogLevel != LOG_OFF)
            //emit logOutput("ASTAP does not support multi-threaded solves.  Disabling that option");
        params.multiAlgorithm = NOT_MULTI;
    }

    if(m_ProcessType == SOLVE  && params.autoDownsample)
    {
        //Take whichever one is bigger
        int imageSize = m_Statistics.width > m_Statistics.height ? m_Statistics.width : m_Statistics.height;
        params.downsample = imageSize / 2048 + 1;
        if(m_SSLogLevel != LOG_OFF){}
            //emit logOutput(QString("Automatically downsampling the image by %1").arg(params.downsample));
    }

    if(m_ProcessType == SOLVE && m_SolverType != SOLVER_ASTAP)
    {
        if(m_SolverType == SOLVER_STELLARSOLVER && m_ExtractorType != EXTRACTOR_INTERNAL)
        {
            if(m_SSLogLevel != LOG_OFF)
                //emit logOutput("StellarSolver only uses the Internal SEP Star Extractor since it doesn't save files to disk. Changing to Internal Star Extractor.");
            m_ExtractorType = EXTRACTOR_INTERNAL;
        }

        if(params.multiAlgorithm == MULTI_AUTO)
        {
            if(m_UseScale && m_UsePosition)
                params.multiAlgorithm = NOT_MULTI;
            else if(m_UsePosition)
                params.multiAlgorithm = MULTI_SCALES;
            else if(m_UseScale)
                params.multiAlgorithm = MULTI_DEPTHS;
            else
                params.multiAlgorithm = MULTI_SCALES;
        }

        if(m_ProcessType == SOLVE && m_SolverType == SOLVER_WATNEYASTROMETRY && params.keepNum < 300)
        {
            //emit logOutput("The Watney Solver needs at least 300 stars. Adjusting keepNum to 300");
            params.keepNum = 300;
        }

        if(params.inParallel)
        {
            if(enoughRAMisAvailableFor(indexFolderPaths))
            {
                if(m_SSLogLevel != LOG_OFF){}
                    //emit logOutput("There should be enough RAM to load the indexes in parallel.");
            }
            else
            {
                if(m_SSLogLevel != LOG_OFF)
                {
                    //emit logOutput("Not enough RAM is available on this system for loading the index files you have in parallel");
                    //emit logOutput("Disabling the inParallel option.");
                }
                params.inParallel = false;
            }
        }
    }

    return true;
}

//This allows us to start multiple threads to search simulaneously in separate threads/cores
//to attempt to efficiently use modern multi core computers to speed up the solve
void StellarSolver::parallelSolve()
{
    //printProcessMemory("parallelSolve start");
    if(params.multiAlgorithm == NOT_MULTI || !(m_SolverType == SOLVER_STELLARSOLVER || m_SolverType == SOLVER_LOCALASTROMETRY))
        return;
    //qDeleteAll(parallelSolvers);
    for (auto* solver : parallelSolvers) {
        if(solver != nullptr){
            delete solver; // 释放每个指针指向的内存（核心等效 qDeleteAll）
        }
    }
    parallelSolvers.clear();
    m_ParallelSolversFinishedCount = 0;
    m_ParallelWinnerFound = false;
    int threads = static_cast<int>(std::thread::hardware_concurrency());
    if(threads <= 0)
        threads = 1;
    //std::cout << "threads: " << threads << std::endl;

    //printProcessMemory("Solving by allocating the number of threads");
    if(params.multiAlgorithm == MULTI_SCALES)
    {
        //Attempt to search on multiple scales
        //Note, originally I had each parallel solver getting equal ranges, but solves are faster on bigger scales
        //So now I'm giving the bigger scale solvers more of a range to work with.
        double minScale;
        double maxScale;
        ScaleUnits units;
        if(m_UseScale)
        {
            minScale = m_ScaleLow;
            maxScale = m_ScaleHigh;
            units = m_ScaleUnit;
        }
        else
        {
            minScale = params.minwidth;
            maxScale = params.maxwidth;
            units = DEG_WIDTH;
        }
        double scaleConst = (maxScale - minScale) / pow(threads, 2);
        if(m_SSLogLevel != LOG_OFF)
            //emit logOutput(QString("Starting %1 threads to solve on multiple scales").arg(threads));
        for(int thread = 0; thread < threads; thread++)
        {
            double low = minScale + scaleConst * pow(thread, 2);
            double high = minScale + scaleConst * pow(thread + 1, 2);
            ExtractorSolver *solver = m_ExtractorSolver->spawnChildSolver(thread);
            solver->setFinishedCallback(std::bind(&StellarSolver::testFinishParallelSolve, this, std::placeholders::_1, std::placeholders::_2));
            //connect(solver, &ExtractorSolver::finished, this, &StellarSolver::finishParallelSolve);
            if (m_ProcessType == SOLVE && m_SolverType == SOLVER_STELLARSOLVER &&
                m_ExtractorSolver->m_ActiveParameters.downsample != 1 &&
                m_ExtractorSolver->scaleunit == ARCSEC_PER_PIX)
            {
                // The main solver downsamples and accouts for this in the search scale
                // but the spawned solvers also need that accounting.
                double d = m_ExtractorSolver->m_ActiveParameters.downsample;
                solver->setSearchScale(low*d, high*d, units);
            }
            else
                solver->setSearchScale(low, high, units);
            parallelSolvers.push_back(solver);
            if(m_SSLogLevel != LOG_OFF){}
                //emit logOutput(QString("Solver # %1, Low %2, High %3 %4").arg(parallelSolvers.size()).arg(low).arg(high).arg(
                                   //getScaleUnitString()));
        }
    }
    //Note: it might be useful to do a parallel solve on multiple positions, but I am afraid
    //that since it searches in a circle around the search position, it might be difficult to make it
    //search a square grid without either missing sections of sky or overlapping search regions.
    else if(params.multiAlgorithm == MULTI_DEPTHS)
    {
        //Attempt to search on multiple depths
        int sourceNum = 200;
        if(params.keepNum != 0)
            sourceNum = params.keepNum;
        int inc = sourceNum / threads;
        //We don't need an unnecessary number of threads
        if(inc < 10)
            inc = 10;
        if(m_SSLogLevel != LOG_OFF)
            //emit logOutput(QString("Starting %1 threads to solve on multiple depths").arg(sourceNum / inc));
        for(int i = 1; i < sourceNum; i += inc)
        {
            ExtractorSolver *solver = m_ExtractorSolver->spawnChildSolver(i);
            solver->setFinishedCallback(std::bind(&StellarSolver::testFinishParallelSolve, this, std::placeholders::_1, std::placeholders::_2));
            //connect(solver, &ExtractorSolver::finished, this, &StellarSolver::finishParallelSolve);
            solver->depthlo = i;
            solver->depthhi = i + inc;
            parallelSolvers.push_back(solver);
            if(m_SSLogLevel != LOG_OFF){}
                //emit logOutput(QString("Child Solver # %1, Depth Low %2, Depth High %3").arg(parallelSolvers.size()).arg(i).arg(i + inc));
        }
    }

    //printProcessMemory("assignment complete");
    for(auto &solver : parallelSolvers)
    {
        run_futures.push_back(std::async(
                                    std::launch::async,          // 必须指定 async，确保创建新线程
                                    &ExtractorSolver::runImpl,  // 你的原有求解函数
                                    solver                        // 当前对象指针
                                )
                              );
    }

    std::vector<bool> futureDone(run_futures.size(), false);
    size_t futuresRemaining = run_futures.size();
    while(futuresRemaining > 0)
    {
        bool madeProgress = false;
        for(size_t i = 0; i < run_futures.size(); ++i)
        {
            if(futureDone[i])
                continue;

            if(!run_futures[i].valid())
            {
                futureDone[i] = true;
                --futuresRemaining;
                madeProgress = true;
                continue;
            }

            if(run_futures[i].wait_for(std::chrono::milliseconds(0)) != std::future_status::ready)
                continue;

            try {
                run_futures[i].get();
            } catch (const std::exception& e) {
                std::cout << "Solver thread failed: " << e.what() << std::endl;
            }
            futureDone[i] = true;
            --futuresRemaining;
            madeProgress = true;
        }

        if(m_ParallelWinnerFound.load())
        {
            for(auto &solver : parallelSolvers)
            {
                if(solver != nullptr)
                    solver->abort();
            }
        }

        if(!madeProgress)
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
    run_futures.clear();

    const bool winnerFound = m_ParallelWinnerFound.load();
    m_HasSolved = winnerFound;
    m_HasFailed = !winnerFound;
    m_isRunning = false;

    for(auto solver : parallelSolvers){
        if(solver != nullptr){
            solver->clearFinishedCallback();
            delete solver;
        }
    }
    parallelSolvers.clear();
    //printProcessMemory("parallelSolve end");
}

bool StellarSolver::parallelSolversAreRunning() const
{
    for(const auto &future : run_futures)
    {
        if (!future.valid())
            continue;

        try {
            const std::future_status status = future.wait_for(std::chrono::milliseconds(0));
            if (status != std::future_status::ready)
                return true;
        }catch (const std::future_error& e) {
            (void)e;
        }
    }

    return false;
}
void StellarSolver::processFinished(int code)
{

    numStars  = m_ExtractorSolver->getNumStarsFound();
    matchQuadsFound = m_ExtractorSolver->getMatchQuadsFound();
    if(code == 0)
    {
        if(m_ProcessType == SOLVE && m_ExtractorSolver->solvingDone())
        {
            solution = m_ExtractorSolver->getSolution();
            solutionIndexNumber = m_ExtractorSolver->getSolutionIndexNumber();
            solutionHealpix = m_ExtractorSolver->getSolutionHealpix();
            m_SolverStars = m_ExtractorSolver->getStarList();
            if(m_ExtractorSolver->hasWCSData())
            {
                hasWCS = true;
                wcsData = m_ExtractorSolver->getWCSData();
                wcsData = m_ExtractorSolver->getWCSData();
                if(m_ExtractorStars.size() > 0)
                    wcsData.appendStarsRAandDEC(m_ExtractorStars);
            }
            m_HasSolved = true;
        }
        else if((m_ProcessType == EXTRACT || m_ProcessType == EXTRACT_WITH_HFR) && m_ExtractorSolver->extractionDone())
        {
            m_ExtractorStars = m_ExtractorSolver->getStarList();
            background = m_ExtractorSolver->getBackground();
            m_CalculateHFR = m_ExtractorSolver->isCalculatingHFR();
            if(hasWCS)
                wcsData.appendStarsRAandDEC(m_ExtractorStars);
            m_HasExtracted = true;
        }
    }
    else{
        m_HasFailed = true;
        std::cout<<"code == 0"<<std::endl;
    }


    m_isRunning = false;

    //emit ready();
    //emit finished();
}

int StellarSolver::whichSolver(ExtractorSolver *solver)
{
//    for(int i = 0; i < parallelSolvers.size(); i++ )
//    {
//        if(parallelSolvers.at(i) == solver)
//            return i + 1;
//    }

    int count = 0; // 替代原循环下标 i
        for (auto iter = parallelSolvers.begin(); iter != parallelSolvers.end(); ++iter, ++count) {
            // 替代 parallelSolvers.at(i) == solver
            if (*iter == solver) {
                return count + 1; // 原逻辑返回 i+1，此处 count 等价 i
            }
        }
    return 0;
}

//This slot listens for signals from the child solvers that they are in fact done with the solve
// void StellarSolver::finishParallelSolve(int success)
// {
//     bool emitReady = false;
//     bool emitFinished = false;

//     m_ParallelSolversFinishedCount++;
//     ExtractorSolver *reportingSolver; //= qobject_cast<ExtractorSolver*>(sender());
//     if(!reportingSolver)
//         return;

//     if(success == 0 && !m_HasSolved)
//     {
//         for(auto &solver : parallelSolvers)
//         {
//             //disconnect(solver, &ExtractorSolver::logOutput, this, &StellarSolver::logOutput);
//             if(solver != reportingSolver ) //&& solver->isRunning()
//                 solver->abort();
//         }
//         if(m_AstrometryLogLevel != SSolver::LOG_NONE || m_SSLogLevel != SSolver::LOG_OFF)
//         {
//             for(auto solver : parallelSolvers);
//                 //disconnect(solver, &ExtractorSolver::logOutput, m_ExtractorSolver.get(), &ExtractorSolver::logOutput);
//         }
//         if(m_SSLogLevel != LOG_OFF)
//         {
//             //emit logOutput(QString("Successfully solved with child solver: %1").arg(whichSolver(reportingSolver)));
//             //emit logOutput("Shutting down other child solvers");
//         }

//         numStars = reportingSolver->getNumStarsFound();
//         solution = reportingSolver->getSolution();
//         solutionIndexNumber = reportingSolver->getSolutionIndexNumber();
//         solutionHealpix = reportingSolver->getSolutionHealpix();
//         m_SolverStars = reportingSolver->getStarList();

//         if(reportingSolver->hasWCSData())
//         {
//             wcsData = reportingSolver->getWCSData();
//             hasWCS = true;
//             if(m_ExtractorStars.size() > 0)
//                 wcsData.appendStarsRAandDEC(m_ExtractorStars);
//             m_isRunning = false;
//         }
//         m_HasSolved = true;
//         m_ExtractorSolver->cleanupTempFiles();
//         emitReady = true;
//     }
//     else
//     {
//         //disconnect(reportingSolver, &ExtractorSolver::finished, this, &StellarSolver::finishParallelSolve);
//         if(m_AstrometryLogLevel != SSolver::LOG_NONE || m_SSLogLevel != SSolver::LOG_OFF){}
//             //disconnect(reportingSolver, &ExtractorSolver::logOutput, m_ExtractorSolver.get(), &ExtractorSolver::logOutput);
//         if(m_SSLogLevel != LOG_OFF && !m_HasSolved){}
//             //emit logOutput(QString("Child solver: %1 did not solve or was aborted").arg(whichSolver(reportingSolver)));
//     }

//     if(m_ParallelSolversFinishedCount == parallelSolvers.size())
//     {
//         m_isRunning = false;
//         if(!m_HasSolved){
//             m_HasFailed = true;
//             emitReady = true; //Since this was emitted earlier if it had been solved
//         }
//         for(auto solver : parallelSolvers){
//             if(solver != nullptr){
//                 delete solver;
//             }
//         }
//         parallelSolvers.clear();
//         m_ExtractorSolver->cleanupTempFiles();
//         emitFinished=true;
//         std::cout<<"emitFinished=true;"<<std::endl;
//     }

//     //if (emitReady) emit ready();
//     //if (emitFinished) emit finished();
// }

void StellarSolver::testFinishParallelSolve(int succes, ExtractorSolver *reportingSolver)
{
    ++m_ParallelSolversFinishedCount;

    if(succes != 0 || reportingSolver == nullptr)
        return;

    bool expected = false;
    if(!m_ParallelWinnerFound.compare_exchange_strong(expected, true))
        return;

    {
        std::lock_guard<std::mutex> resultLock(m_ParallelResultMutex);
        numStars = reportingSolver->getNumStarsFound();
        matchQuadsFound = reportingSolver->getMatchQuadsFound();
        solution = reportingSolver->getSolution();
        solutionIndexNumber = reportingSolver->getSolutionIndexNumber();
        solutionHealpix = reportingSolver->getSolutionHealpix();
        m_SolverStars = reportingSolver->getStarList();

        hasWCS = reportingSolver->hasWCSData();
        if(hasWCS)
        {
            wcsData = reportingSolver->getWCSData();
            if(!m_ExtractorStars.empty())
                wcsData.appendStarsRAandDEC(m_ExtractorStars);
        }
    }

    for(auto &solver : parallelSolvers)
    {
        if(solver != nullptr && solver != reportingSolver)
            solver->abort();
    }

    if(m_ExtractorSolver)
        m_ExtractorSolver->cleanupTempFiles();
}

std::string StellarSolver::raString(double ra)
{
    char rastr[32];
    ra2hmsstring(ra, rastr);
    return rastr;
}

std::string StellarSolver::decString(double dec)
{
    char decstr[32];
    dec2dmsstring(dec, decstr);
    return decstr;
}

bool StellarSolver::wcsToPixel(const FITSImage::wcs_point &skyPoint, PointF &pixelPoint)
{
    if(hasWCS)
    {
        wcsData.wcsToPixel(skyPoint, pixelPoint);
        return true;
    }
    return false;
}

bool StellarSolver::pixelToWCS(const PointF &pixelPoint, FITSImage::wcs_point &skyPoint)
{
    if(hasWCS)
    {
        wcsData.pixelToWCS(pixelPoint, skyPoint);
        return true;
    }
    return false;
}

//This is the abort method.  It works in different ways for the different solvers.
void StellarSolver::abort()
{
  for(auto &solver : parallelSolvers)
      if(solver != nullptr)
          solver->abort();
  if(m_ExtractorSolver)
      m_ExtractorSolver->abort();
}

//This is the abort and wait method, it is useful if you want the solver to be all shut down before moving on
void StellarSolver::abortAndWait()
{
    abort();
    for(auto &future : run_futures)
    {
        if(future.valid())
            future.wait();
    }
    if(m_thread.joinable())
        m_thread.join();
}

//This method checks all the solvers and the internal running boolean to determine if anything is running.
bool StellarSolver::isRunning() const
{
    return m_isRunning || parallelSolversAreRunning();
}

//This method uses a fwhm value to generate the conv filter the star extractor will use.
std::vector<float> StellarSolver::generateConvFilter(SSolver::ConvFilterType filter, double fwhm)
{
    std::vector<float> convFilter;
    int size = abs(ceil(fwhm));
    double amplitude = 1.0;
    if(filter == SSolver::CONV_DEFAULT)
    {
        convFilter = {1, 2, 1,
                      2, 4, 2,
                      1, 2, 1
                     };
    }
    else if(filter == SSolver::CONV_CUSTOM)
    {
        //Error! Generate Conv Filter should not get called if using a custom conv filter
    }
    else if(filter == SSolver::CONV_GAUSSIAN)
    {
        for(int y = -size; y <= size; y++ )
        {
            for(int x = -size; x <= size; x++ )
            {
                double value = amplitude * exp( ( -4.0 * log(2.0) * pow(sqrt( pow(x, 2) + pow(y, 2) ), 2) ) / pow(size * 1.5, 2));
                convFilter.push_back(value);
            }
        }
    }
    else if(filter == SSolver::CONV_MEXICAN_HAT)
    {

        for(int y = -size; y <= size; y++ )
        {
            for(int x = -size; x <= size; x++ )
            {
                //Formula inspired by astropy package
                double rr_ww = (pow(x, 2) + pow(y, 2)) / (2 * pow(size, 2));
                convFilter.push_back(amplitude * (1 - rr_ww) * exp(- rr_ww));
            }
        }
    }
    else if(filter == SSolver::CONV_TOP_HAT)
    {
        for(int y = -size; y <= size; y++ )
        {
            for(int x = -size; x <= size; x++ )
            {
                double a = 0;
                if(1.2*abs(x)/size + 1.2*abs(y)/size <= 1)
                    a = 1.0;
                else a = 0;

                convFilter.push_back(amplitude * a);
            }
        }
    }
    else if(filter == SSolver::CONV_RING)
    {
        for(int y = -size; y <= size; y++ )
        {
            for(int x = -size; x <= size; x++ )
            {
                double value1 = amplitude * exp( ( -4.0 * log(2.0) * pow(sqrt( pow(x, 2) + pow(y, 2) ), 2) ) / pow(size, 2));
                double value2 = amplitude * exp( ( -4.0 * log(2.0) * pow(sqrt( pow(x, 2) + pow(y, 2) ), 2) ) / pow(size/2.0, 2));
                convFilter.push_back(value1 - value2);
            }
        }
    }
    else
    {
        convFilter = {1, 2, 1,
                      2, 4, 2,
                      1, 2, 1
                     };
    }
    return convFilter;
}

void StellarSolver::updateConvolutionFilter()
{
    if(params.convFilterType == SSolver::CONV_CUSTOM)
        return;
    convFilter.clear();
    convFilter = generateConvFilter(params.convFilterType, params.fwhm);
}

std::list<Parameters> StellarSolver::getBuiltInProfiles()
{
    std::list<Parameters> profileList;

    Parameters defaultProfile;
    defaultProfile.listName = "1-Default";
    defaultProfile.description = "Default profile. Generic and not optimized for any specific purpose.";
    profileList.push_back(defaultProfile);

    Parameters singleThreadSolving;
    singleThreadSolving.listName = "2-SingleThreadSolving";
    singleThreadSolving.description = "Profile intended for Plate Solving telescopic sized images in a single CPU Thread";
    singleThreadSolving.multiAlgorithm = NOT_MULTI;
    singleThreadSolving.minwidth = 0.1;
    singleThreadSolving.maxwidth = 10;
    singleThreadSolving.keepNum = 50;
    singleThreadSolving.initialKeep = 500;
    singleThreadSolving.maxEllipse = 1.5;
    singleThreadSolving.convFilterType = SSolver::CONV_GAUSSIAN;
    singleThreadSolving.fwhm = 4;
    profileList.push_back(singleThreadSolving);

    Parameters parLargeSolving;
    parLargeSolving.listName = "3-LargeScaleSolving";
    parLargeSolving.description = "Profile intended for Plate Solving camera lens sized images";
    parLargeSolving.minwidth = 10;
    parLargeSolving.maxwidth = 180;
    parLargeSolving.keepNum = 50;
    parLargeSolving.initialKeep = 500;
    parLargeSolving.maxEllipse = 1.5;
    parLargeSolving.convFilterType = SSolver::CONV_GAUSSIAN;
    parLargeSolving.fwhm = 4;
    profileList.push_back(parLargeSolving);

    Parameters parSmallSolving;
    parSmallSolving.listName = "4-SmallScaleSolving";
    parSmallSolving.description = "Profile intended for Plate Solving telescopic sized images";
    parSmallSolving.minwidth = 0.1;
    parSmallSolving.maxwidth = 10;
    parSmallSolving.keepNum = 50;
    parSmallSolving.initialKeep = 500;
    parSmallSolving.maxEllipse = 1.5;
    parSmallSolving.convFilterType = SSolver::CONV_GAUSSIAN;
    parSmallSolving.fwhm = 4;
    profileList.push_back(parSmallSolving);

    Parameters allStars;
    allStars.listName = "5-AllStars";
    allStars.description = "Profile for the source extraction of all the stars in an image.";
    allStars.maxEllipse = 1.5;
    allStars.convFilterType = SSolver::CONV_GAUSSIAN;
    allStars.fwhm = 2;
    allStars.r_min = 2;
    profileList.push_back(allStars);

    Parameters smallStars;
    smallStars.listName = "6-SmallSizedStars";
    smallStars.description = "Profile optimized for source extraction of smaller stars.";
    smallStars.maxEllipse = 1.5;
    smallStars.convFilterType = SSolver::CONV_GAUSSIAN;
    smallStars.fwhm = 2;
    smallStars.r_min = 2;
    smallStars.maxSize = 5;
    smallStars.initialKeep = 500;
    smallStars.saturationLimit = 80;
    profileList.push_back(smallStars);

    Parameters mid;
    mid.listName = "7-MidSizedStars";
    mid.description = "Profile optimized for source extraction of medium sized stars.";
    mid.maxEllipse = 1.5;
    mid.minarea = 20;
    mid.convFilterType = SSolver::CONV_GAUSSIAN;
    mid.fwhm = 4;
    mid.r_min = 5;
    mid.removeDimmest = 20;
    mid.minSize = 2;
    mid.maxSize = 10;
    mid.initialKeep = 500;
    mid.saturationLimit = 80;
    profileList.push_back(mid);

    Parameters big;
    big.listName = "8-BigSizedStars";
    big.description = "Profile optimized for source extraction of larger stars.";
    big.maxEllipse = 1.5;
    big.minarea = 40;
    big.convFilterType = SSolver::CONV_GAUSSIAN;
    big.fwhm = 8;
    big.r_min = 20;
    big.minSize = 5;
    big.initialKeep = 500;
    big.removeDimmest = 50;
    profileList.push_back(big);

    return profileList;
}

//QList<SSolver::Parameters> StellarSolver::loadSavedOptionsProfiles(const QString &savedOptionsProfiles)
//{
//    QList<SSolver::Parameters> optionsList;
//    if(!QFileInfo::exists(savedOptionsProfiles))
//    {
//        return StellarSolver::getBuiltInProfiles();
//    }
//    QSettings settings(savedOptionsProfiles, QSettings::IniFormat);
//    QStringList groups = settings.childGroups();
//    foreach(const QString &group, groups)
//    {
//        settings.beginGroup(group);
//        QStringList keys = settings.childKeys();
//        QMap<QString, QVariant> map;
//        foreach(const QString &key, keys)
//            map.insert(key, settings.value(key));
//        SSolver::Parameters newParams = SSolver::Parameters::convertFromMap(map);
//        settings.endGroup();
//        optionsList.append(newParams);
//    }
//    return optionsList;
//}

void StellarSolver::setParameterProfile(SSolver::Parameters::ParametersProfile profile)
{
    std::list<Parameters> profileList = getBuiltInProfiles();
    if ((int)profile >= profileList.size())
    {
        throw std::out_of_range("list index out of range"); // 等效 QList::at() 越界行为
    }
    auto it = profileList.begin();
    std::advance(it, (int)profile); // 移动迭代器到指定索引

    setParameters(*it);
}

void StellarSolver::setUseSubframe(SSolver::Rect frame)
{
    int x = frame.x;
    int y = frame.y;
    int w = frame.width;
    int h = frame.height;
    if(w < 0)
    {
        x = x + w; //It's negative
        w = -w;
    }
    if(h < 0)
    {
        y = y + h; //It's negative
        h = -h;
    }
    if(x < 0)
        x = 0;
    if(y < 0)
        y = 0;
    if(x > m_Statistics.width)
        x = m_Statistics.width;
    if(y > m_Statistics.height)
        y = m_Statistics.height;

    useSubframe = true;
    m_Subframe = SSolver::Rect(x, y, w, h);
}

//This is a convenience function used to set all the scale parameters based on the FOV high and low values wit their units.
void StellarSolver::setSearchScale(double fov_low, double fov_high, const std::string &scaleUnits)
{
    if(scaleUnits == "dw" || scaleUnits == "degw" || scaleUnits == "degwidth")
        setSearchScale(fov_low, fov_high, DEG_WIDTH);
    if(scaleUnits == "app" || scaleUnits == "arcsecperpix")
        setSearchScale(fov_low, fov_high, ARCSEC_PER_PIX);
    if(scaleUnits == "aw" || scaleUnits == "amw" || scaleUnits == "arcminwidth")
        setSearchScale(fov_low, fov_high, ARCMIN_WIDTH);
    if(scaleUnits == "focalmm")
        setSearchScale(fov_low, fov_high, FOCAL_MM);
}

//This is a convenience function used to set all the scale parameters based on the FOV high and low values wit their units.
void StellarSolver::setSearchScale(double fov_low, double fov_high, ScaleUnits units)
{
    m_UseScale = true;
    //L
    m_ScaleLow = fov_low;
    //H
    m_ScaleHigh = fov_high;
    //u
    m_ScaleUnit = units;
}

//This is a convenience function used to set all the search position parameters based on the ra, dec, and radius
//Warning!!  This method accepts the RA in decimal form and then will convert it to degrees for Astrometry.net
void StellarSolver::setSearchPositionRaDec(double ra, double dec)
{
    setSearchPositionInDegrees(ra * 15.0, dec);
}

//This is a convenience function used to set all the search position parameters based on the ra, dec, and radius
//Warning!!  This method accepts the RA in degrees just like the DEC
void StellarSolver::setSearchPositionInDegrees(double ra, double dec)
{
    m_UsePosition = true;
    //3
    m_SearchRA = ra;
    //4
    m_SearchDE = dec;
}



bool StellarSolver::appendStarsRAandDEC(std::list<FITSImage::Star> &stars)
{
    if(hasWCS)
        return wcsData.appendStarsRAandDEC(stars);
    return false;
}

//This function should get the system RAM in bytes.  I may revise it later to get the currently available RAM
//But from what I read, getting the Available RAM is inconsistent and buggy on many systems.
bool StellarSolver::getAvailableRAM(double &availableRAM, double &totalRAM)
{
#ifdef _WIN32
    MEMORYSTATUSEX memoryStatus;
    memoryStatus.dwLength = sizeof(memoryStatus);
    if (!GlobalMemoryStatusEx(&memoryStatus))
        return false;

    availableRAM = static_cast<double>(memoryStatus.ullAvailPhys);
    totalRAM = static_cast<double>(memoryStatus.ullTotalPhys);
    return availableRAM > 0 && totalRAM > 0;
#else
    std::ifstream memInfoFile("/proc/meminfo");
    if (!memInfoFile.is_open()) {
        return false; // 打开文件失败
    }

    std::string line;
    long memFreeKB = 0;   // 可用内存（KB）
    long memTotalKB = 0;  // 总内存（KB）

    // 逐行解析 /proc/meminfo
    while (std::getline(memInfoFile, line)) {
        std::istringstream lineStream(line);
        std::string key;
        long value;
        std::string unit; // 单位（如 "kB"）

        // 解析格式："MemFree:   123456 kB"
        lineStream >> key >> value >> unit;

        // 匹配 MemFree（可用内存）
        if (key == "MemFree:") {
            memFreeKB = value;
        }
        // 匹配 MemTotal（总内存）
        else if (key == "MemTotal:") {
            memTotalKB = value;
        }

        // 两个值都获取到可提前退出
        if (memFreeKB > 0 && memTotalKB > 0) {
            break;
        }
    }
    memInfoFile.close();

    // 验证解析结果
    if (memFreeKB <= 0 || memTotalKB <= 0) {
        return false;
    }

    // KB 转 B（和原逻辑一致：*1024.0）
    availableRAM = static_cast<double>(memFreeKB) * 1024.0;
    totalRAM = static_cast<double>(memTotalKB) * 1024.0;
    return true;
#endif
}

////This should determine if enough RAM is available to load all the index files in parallel
//bool StellarSolver::enoughRAMisAvailableFor(const QStringList &indexFolders)
//{
//    double totalSize = 0;

//    foreach(const QString &folder, indexFolders)
//    {
//        QDir dir(folder);
//        if(dir.exists())
//        {
//            dir.setNameFilters(QStringList() << "*.fits" << "*.fit");
//            QFileInfoList indexInfoList = dir.entryInfoList();
//            foreach(const QFileInfo &indexInfo, indexInfoList)
//                totalSize += indexInfo.size();
//        }

//    }
//    double availableRAM = 0;
//    double totalRAM = 0;
//    getAvailableRAM(availableRAM, totalRAM);
//    if(availableRAM == 0)
//    {
//        if(m_SSLogLevel != LOG_OFF)
//            //emit logOutput("Unable to determine system RAM for inParallel Option");
//        return false;
//    }
//    double bytesInGB = 1024.0 * 1024.0 *
//                       1024.0; // B -> KB -> MB -> GB , float to make sure it reports the answer with any decimals
//    if(m_SSLogLevel != LOG_OFF)
//    {
//        //emit logOutput(
//            //QString("Evaluating Installed RAM for inParallel Option.  Total Size of Index files: %1 GB, Installed RAM: %2 GB, Free RAM: %3 GB").arg(
//                //totalSize / bytesInGB).arg(totalRAM / bytesInGB).arg(availableRAM / bytesInGB));
//#if defined(Q_OS_MACOS)
//        //emit logOutput("Note: Free RAM for now is reported as Installed RAM on MacOS until I figure out how to get available RAM");
//#endif
//    }
//    return availableRAM > totalSize;
//}

bool StellarSolver::enoughRAMisAvailableFor(const std::vector<std::string> &indexFolders)
{
    double totalSize = 0.0;

        // 遍历所有目录，计算 .fits/.fit 文件总大小
        for (const auto& folder : indexFolders) {
            // 检查目录是否存在
            if (!std::filesystem::is_directory(folder)) {
                continue;
            }

            // 遍历目录下的文件，过滤 .fits/.fit
            try {
                for (const auto& entry : std::filesystem::directory_iterator(folder)) {
                    // 跳过目录，只处理文件
                    if (!entry.is_regular_file()) {
                        continue;
                    }

                    // 获取文件扩展名（小写）
                    std::string ext = entry.path().extension().string();
                    for (char& c : ext) c = tolower(c); // 统一转小写，避免大小写问题

                    // 过滤 .fits/.fit 文件
                    if (ext == ".fits" || ext == ".fit") {
                        // 获取文件大小（字节）
                        totalSize += std::filesystem::file_size(entry.path());
                    }
                }
            } catch (const std::filesystem::filesystem_error& e) {
                // 捕获目录遍历异常（如权限不足）
                //qDebug()<<"Failed to traverse folder: " << std::string(e.what());
                continue;
            }
        }

        // 获取系统可用/总内存
        double availableRAM = 0.0;
        double totalRAM = 0.0;
        if (!getAvailableRAM(availableRAM, totalRAM)) {
            return false;
        }

        // 字节转 GB（保留小数）
        const double bytesInGB = 1024.0 * 1024.0 * 1024.0;

//        // 输出日志（替代原 //emit logOutput）
//        if (ssLogLevel != LOG_OFF && logCallback) {
//            // 格式化日志字符串（替代 QString::arg）
//            char logBuf[512];
//            snprintf(logBuf, sizeof(logBuf),
//                     "Evaluating Installed RAM for inParallel Option.  Total Size of Index files: %.2f GB, Installed RAM: %.2f GB, Free RAM: %.2f GB",
//                     totalSize / bytesInGB,
//                     totalRAM / bytesInGB,
//                     availableRAM / bytesInGB);
//            logCallback(std::string(logBuf));

//            // macOS 特殊提示
//    #if defined(__APPLE__)
//            logCallback("Note: Free RAM for now is reported as Installed RAM on MacOS until I figure out how to get available RAM");
//    #endif
//        }
        // 判断可用内存是否大于文件总大小
        return availableRAM > totalSize;
}

// Taken from: http://www1.phys.vt.edu/~jhs/phys3154/snr20040108.pdf
double StellarSolver::snr(const FITSImage::Background &background,
                          const FITSImage::Star &star,
                          double gain)
{
    const double numPixelsInSkyEstimate = background.bw * background.bh;
    const double varSky = background.globalrms * background.globalrms;

    if (numPixelsInSkyEstimate <= 0 || gain <= 0)
        return 0;

    // It seems SEP flux subtracts out the background, so no need
    // for numer = flux - star.numPixels * mean;
    const double numer = star.flux;
    const double denom = sqrt( numer / gain + star.numPixels * varSky  * (1 + 1 / numPixelsInSkyEstimate));
    if (denom <= 0)
        return 0;
    return numer / denom;

}
