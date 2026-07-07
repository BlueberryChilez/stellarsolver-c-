#include "poa_astrometry_solver.h"

#include <stellarsolver.h>
#include <fileio.h>
#include <cstdint>
#include <cmath>
#include <iomanip>
#include <limits>

//#include "wcs.h"
//#include "wcslib/wcserr.h"
//#include "nelder-mead.h"

// 高精度圆周率与弧度/角度转换常量
constexpr double PI = 3.1415926535897932384626433832795;

namespace
{
double normalizeAngleTo180(double angle_deg)
{
    angle_deg = std::fmod(angle_deg, 360.0);
    if(angle_deg < 0.0)
        angle_deg += 360.0;
    if(angle_deg > 180.0)
        angle_deg -= 360.0;
    return angle_deg;
}

double radiansToDegrees(double radians)
{
    return radians * 180.0 / PI;
}

ScaleUnits toStellarScaleUnit(POAAstrometrySolver::ScaleUnit unit)
{
    switch(unit)
    {
    case POAAstrometrySolver::ScaleUnit::DegWidth:
        return DEG_WIDTH;
    case POAAstrometrySolver::ScaleUnit::ArcminWidth:
        return ARCMIN_WIDTH;
    case POAAstrometrySolver::ScaleUnit::ArcsecPerPixel:
        return ARCSEC_PER_PIX;
    case POAAstrometrySolver::ScaleUnit::FocalMm:
        return FOCAL_MM;
    }
    return ARCSEC_PER_PIX;
}

void deriveAstapCompatibleFields(POAAstrometrySolver::SolveResult &result)
{
    const double scaleX = std::hypot(result.CD1_1, result.CD2_1);
    const double scaleY = std::hypot(result.CD1_2, result.CD2_2);
    if(scaleX <= 0.0 || scaleY <= 0.0 ||
       !std::isfinite(scaleX) || !std::isfinite(scaleY))
    {
        return;
    }

    const double det = result.CD1_1 * result.CD2_2 - result.CD1_2 * result.CD2_1;
    result.CDELT1 = (det >= 0.0) ? scaleX : -scaleX;
    result.CDELT2 = scaleY;

    result.CROTA1 = normalizeAngleTo180(
        radiansToDegrees(std::atan2(result.CD2_1 / result.CDELT1,
                                    result.CD1_1 / result.CDELT1)));
    result.CROTA2 = normalizeAngleTo180(
        radiansToDegrees(std::atan2(-result.CD1_2 / result.CDELT2,
                                    result.CD2_2 / result.CDELT2)));

    const double pixelScaleArcsec =
        (std::abs(result.CDELT1) + std::abs(result.CDELT2)) * 0.5 * 3600.0;
    result.SECPIX1 = pixelScaleArcsec;
    result.SECPIX2 = pixelScaleArcsec;
}
}

POAAstrometrySolver::POAAstrometrySolver()
    : m_pStellarSolver(std::make_unique<StellarSolver>())
{
    this->set_db_path(db_path);
}

POAAstrometrySolver::~POAAstrometrySolver() = default;

// 错误处理宏（简化 WCSLIB 错误检测）
// #define CHECK_WCS_ERROR(wcs, status) \
// if (status != 0) { \
//         std::string errMsg = "WCS 错误（代码：" + std::to_string(status) + ")"; \
//         if (wcs->err != nullptr && wcs->err->msg != nullptr) { \
//             errMsg += ": " + std::string(wcs->err->msg); \
//     } \
//         throw std::runtime_error(errMsg); \
// }

bool POAAstrometrySolver::SolveImage(const std::string &path, imageWcs &wcs)
{
    fileio imageLoader;
    if(!imageLoader.loadImageBufferOnly(path))
    {
        return false;
    }

    FITSImage::Statistic stats = imageLoader.getStats();
    const uint8_t *imageBuffer = imageLoader.getImageBufferView();

    if(!m_pStellarSolver->loadNewImageBuffer(stats, imageBuffer))
        return false;
    configure_solver_for_image();
    if(m_solveOptions.use_index_fov_filter && m_indexFiles.empty())
        return false;

    // std::vector<std::string> dir;
    // dir.push_back(db_path) ;
    // std::cout << "db_path: " << db_path << std::endl;
    // std::vector<std::string> indexFiles = StellarSolver::getIndexFiles(dir, -1, 0);
    // std::cout << "The number of index files found: " << indexFiles.size() << std::endl;
    // for (const std::string& file : indexFiles) {
    //     std::cout << "index file: "<< file.c_str() << std::endl;
    // }

    if(!m_pStellarSolver->solve())
    {
        //printf("Solver Failed\n");
        // Return false only when StellarSolver reports a hard failure.
        if (m_pStellarSolver->failed()) {
            return false;
        }
    }
    return fill_wcs_from_solution(wcs);

}

bool POAAstrometrySolver::SolveImage(unsigned char const *image, const ImageParas &img_paras, imageWcs &wcs)
{
    if(image == nullptr || img_paras.width <= 0 || img_paras.height <= 0 ||
       (img_paras.channels != 1 && img_paras.channels != 3) ||
       (img_paras.bit_depth != 8 && img_paras.bit_depth != 16))
    {
        return false;
    }

    const uint64_t sampleCount =
        static_cast<uint64_t>(img_paras.width) * static_cast<uint64_t>(img_paras.height);
    if(sampleCount > std::numeric_limits<uint32_t>::max() ||
       img_paras.width > std::numeric_limits<uint16_t>::max() ||
       img_paras.height > std::numeric_limits<uint16_t>::max())
    {
        return false;
    }

    FITSImage::Statistic stats;
    stats.width = static_cast<uint16_t>(img_paras.width);
    stats.height = static_cast<uint16_t>(img_paras.height);
    stats.bytesPerPixel = img_paras.bit_depth / 8;
    stats.channels = static_cast<uint8_t>(img_paras.channels);
    stats.samples_per_channel = static_cast<uint32_t>(sampleCount);

    switch (stats.bytesPerPixel) {
    case 1:
        stats.dataType = SEP_TBYTE;
        break;
    case 2:
        stats.dataType = TUSHORT;
        break;
    default:
        return false;
    }

    // std::vector<std::string> dir;
    // dir.push_back(db_path) ;
    // std::vector<std::string> indexFiles = StellarSolver::getIndexFiles(dir, -1, 0);
    // std::cout << "The number of index files found: " << indexFiles.size() << std::endl;
    // for (const std::string& file : indexFiles) {
    //     std::cout << "index file: "<< file.c_str() << std::endl;
    // }


    // Parameters parameters;

    if(!m_pStellarSolver->loadNewImageBuffer(stats, image))
        return false;
    configure_solver_for_image();
    if(m_solveOptions.use_index_fov_filter && m_indexFiles.empty())
        return false;

    if(!m_pStellarSolver->solve())
    {
        // Return false only when StellarSolver reports a hard failure.
        if (m_pStellarSolver->failed()) {
            return false;
        }
    }

    return fill_wcs_from_solution(wcs);

}

// 定义归一化到 [0°, 360°] 的函数（匹配FITS文件的显示规则）
double POAAstrometrySolver::normalize_angle_to_0_360(double angle) {
    angle = fmod(angle, 360.0); // 取模，先把角度限制在 [-360°, 360°]
    if (angle < 0.0) { // 负数角度加360°，转为0-360°
        angle += 360.0;
    }
    return angle;
}

// 角度归一化辅助函数：将角度归一到 -180~180° 范围（可选）
double POAAstrometrySolver::normalize_angle_to_180(double angle_deg) {
    angle_deg = normalize_angle_to_0_360(angle_deg);
    if (angle_deg > 180.0) {
        angle_deg -= 360.0;
    }
    return angle_deg;
}


POAAstrometrySolver::SolveResult POAAstrometrySolver::GetSloverWcsResult(const imageWcs &wcs)
{
    SolveResult result;

    result.selected_stars_num = wcs.stars_num;
    // StellarSolver 公共 API
    result.match_quads_num = wcs.match_quads_num;

    if(wcs.has_linear_wcs)
    {
        result.CRPIX1 = wcs.crpix1;
        result.CRPIX2 = wcs.crpix2;
        result.CRVAL1 = wcs.crval1;
        result.CRVAL2 = wcs.crval2;
        result.CD1_1 = wcs.cd1_1;
        result.CD1_2 = wcs.cd1_2;
        result.CD2_1 = wcs.cd2_1;
        result.CD2_2 = wcs.cd2_2;
        deriveAstapCompatibleFields(result);
        return result;
    }

    // CRPIX: 直接使用 SolveImage 中已计算好的中心像素坐标
    result.CRPIX1 = wcs.center_x;
    result.CRPIX2 = wcs.center_y;

    // CRVAL: 天球中心坐标 (度)
    result.CRVAL1 = wcs.center_ra;
    result.CRVAL2 = wcs.center_dec;

    double pixel_scale_deg = wcs.pixel_scale_arcsec / 3600.0;

    // CD 矩阵: 度/像素
    // StellarSolver 的 orientation 是 CW 格式(北向东顺时针), 需要取反转为 CCW
    // 因此 CD = scale * [ cos(θ)   sin(θ) ]
    //                    [-sin(θ)   cos(θ) ]
    const double fallback_cdelt1 = (wcs.parity < 0) ? pixel_scale_deg : -pixel_scale_deg;
    const double fallback_cdelt2 = pixel_scale_deg;
    double rotation_rad = normalize_angle_to_180(360.0 - wcs.rotation_angle_deg) * PI / 180.0;
    double cos_rot = std::cos(rotation_rad);
    double sin_rot = std::sin(rotation_rad);

    result.CD1_1 = fallback_cdelt1 * cos_rot;
    result.CD1_2 = -fallback_cdelt2 * sin_rot;
    result.CD2_1 = fallback_cdelt1 * sin_rot;
    result.CD2_2 = fallback_cdelt2 * cos_rot;

    // CROTA: 旋转角归一化到 [-180°, 180°]
    result.CROTA1 = normalize_angle_to_180(360.0 - wcs.rotation_angle_deg);
    result.CROTA2 = result.CROTA1;

    // SECPIX: 角秒/像素
    result.SECPIX1 = wcs.pixel_scale_arcsec;
    result.SECPIX2 = wcs.pixel_scale_arcsec;

    // CDELT: 度/像素
    result.CDELT1 = fallback_cdelt1;
    result.CDELT2 = fallback_cdelt2;

    return result;
}


void POAAstrometrySolver::OutputWCSInformation(const SolveResult &result)
{
    std::cout << std::fixed << std::setprecision(16);

    // 逐个输出结果字段（格式与原Qt代码完全一致）
    std::cout << "result.CRVAL1: " << result.CRVAL1 << std::endl;
    std::cout << "result.CRVAL2: " << result.CRVAL2 << std::endl;
    std::cout << "result.CRPIX1: " << result.CRPIX1 << std::endl;
    std::cout << "result.CRPIX2: " << result.CRPIX2 << std::endl;
    std::cout << "result.SECPIX1: " << result.SECPIX1 << std::endl;
    std::cout << "result.SECPIX2: " << result.SECPIX2 << std::endl;
    std::cout << "result.CDELT1: " << result.CDELT1 << std::endl;
    std::cout << "result.CDELT2: " << result.CDELT2 << std::endl;
    std::cout << "result.CROTA1: " << result.CROTA1 << std::endl;
    std::cout << "result.CROTA2: " << result.CROTA2 << std::endl;
    std::cout << "result.CD1_1: " << result.CD1_1 << std::endl;
    std::cout << "result.CD1_2: " << result.CD1_2 << std::endl;
    std::cout << "result.CD2_1: " << result.CD2_1 << std::endl;
    std::cout << "result.CD2_2: " << result.CD2_2 << std::endl;

    std::cout << std::resetiosflags(std::ios::fixed) << std::setprecision(6);
}

void POAAstrometrySolver::set_db_path(const std::string &db_path)
{
    if(m_pStellarSolver)
    {
        std::vector<std::string> vec;
        vec.push_back(db_path);
        m_pStellarSolver->setIndexFolderPaths(vec);
        this->db_path = db_path;
        refresh_index_files();
    }
}

std::string POAAstrometrySolver::get_db_path() const
{
    return db_path;
}

void POAAstrometrySolver::set_solve_options(const SolveOptions &options)
{
    m_solveOptions = options;
    refresh_index_files();
}

const POAAstrometrySolver::SolveOptions &POAAstrometrySolver::get_solve_options() const
{
    return m_solveOptions;
}

void POAAstrometrySolver::set_search_position(double ra_deg, double dec_deg, double radius_deg)
{
    m_solveOptions.use_position = true;
    m_solveOptions.search_ra_deg = ra_deg;
    m_solveOptions.search_dec_deg = dec_deg;
    m_solveOptions.search_radius_deg = radius_deg;
}

void POAAstrometrySolver::clear_search_position()
{
    m_solveOptions.use_position = false;
}

void POAAstrometrySolver::set_search_scale(double low, double high, ScaleUnit unit)
{
    m_solveOptions.use_scale = true;
    m_solveOptions.scale_low = low;
    m_solveOptions.scale_high = high;
    m_solveOptions.scale_unit = unit;
    refresh_index_files();
}

void POAAstrometrySolver::clear_search_scale()
{
    m_solveOptions.use_scale = false;
    refresh_index_files();
}

void POAAstrometrySolver::set_index_filter_by_fov(double fov_width_arcmin,
                                                  double fov_height_arcmin,
                                                  double low_fraction,
                                                  double high_fraction)
{
    m_solveOptions.use_index_fov_filter = true;
    m_solveOptions.fov_width_arcmin = fov_width_arcmin;
    m_solveOptions.fov_height_arcmin = fov_height_arcmin;
    m_solveOptions.index_skymark_low_fraction = low_fraction;
    m_solveOptions.index_skymark_high_fraction = high_fraction;
    refresh_index_files();
}

void POAAstrometrySolver::clear_index_filter()
{
    m_solveOptions.use_index_fov_filter = false;
    refresh_index_files();
}

const std::vector<std::string> &POAAstrometrySolver::get_selected_index_files() const
{
    return m_indexFiles;
}

void POAAstrometrySolver::refresh_index_files()
{
    m_indexFiles.clear();
    if(!m_pStellarSolver)
        return;

    std::vector<std::string> dirs;
    dirs.push_back(db_path);

    if(m_solveOptions.use_index_fov_filter)
    {
        const double minImageSizeArcmin =
            std::min(m_solveOptions.fov_width_arcmin, m_solveOptions.fov_height_arcmin);
        const double maxImageSizeArcmin =
            std::max(m_solveOptions.fov_width_arcmin, m_solveOptions.fov_height_arcmin);
        const double lowFraction = m_solveOptions.index_skymark_low_fraction;
        const double highFraction = m_solveOptions.index_skymark_high_fraction;
        if(minImageSizeArcmin <= 0.0 || maxImageSizeArcmin <= 0.0 ||
           lowFraction <= 0.0 || highFraction < lowFraction)
            return;

        m_indexFiles = StellarSolver::getIndexFilesForSkymarkRange(
            dirs, minImageSizeArcmin * lowFraction, maxImageSizeArcmin * highFraction);
        return;
    }

    if(m_solveOptions.cache_index_files)
    {
        m_indexFiles = StellarSolver::getIndexFiles(
            dirs, m_solveOptions.index_to_use, m_solveOptions.healpix_to_use);
    }
}

void POAAstrometrySolver::configure_solver_for_image()
{
    if(!m_pStellarSolver)
        return;

    Parameters parameter;
    parameter.minarea = m_solveOptions.min_area;
    parameter.threshold_bg_multiple = m_solveOptions.threshold_bg_multiple;
    parameter.initialKeep = m_solveOptions.initial_keep;
    parameter.keepNum = m_solveOptions.keep_stars;
    parameter.maxEllipse = m_solveOptions.max_ellipse;
    parameter.downsample = m_solveOptions.downsample;
    parameter.autoDownsample = m_solveOptions.auto_downsample;
    parameter.solverTimeLimit = m_solveOptions.solver_time_limit_sec;
    parameter.search_radius = m_solveOptions.search_radius_deg;
    parameter.multiAlgorithm = m_solveOptions.use_multi_thread ? MULTI_AUTO : NOT_MULTI;
    parameter.inParallel = m_solveOptions.load_indexes_in_parallel;
    parameter.resort = true;
    m_pStellarSolver->setParameters(parameter);

    std::vector<std::string> dirs;
    dirs.push_back(db_path);
    if(m_solveOptions.use_index_fov_filter)
    {
        // Even an empty result must not fall back to scanning the whole directory.
        m_pStellarSolver->setIndexFolderPaths({});
        m_pStellarSolver->setIndexFilePaths(m_indexFiles);
    }
    else if(m_solveOptions.cache_index_files && !m_indexFiles.empty())
    {
        m_pStellarSolver->setIndexFolderPaths({});
        m_pStellarSolver->setIndexFilePaths(m_indexFiles);
    }
    else
    {
        m_pStellarSolver->setIndexFolderPaths(dirs);
        m_pStellarSolver->setIndexFilePaths({});
    }

    if(m_solveOptions.use_scale && m_solveOptions.scale_high > m_solveOptions.scale_low)
        m_pStellarSolver->setSearchScale(m_solveOptions.scale_low, m_solveOptions.scale_high,
                                         toStellarScaleUnit(m_solveOptions.scale_unit));
    else
        m_pStellarSolver->clearSearchScale();

    if(m_solveOptions.use_position)
        m_pStellarSolver->setSearchPositionInDegrees(m_solveOptions.search_ra_deg, m_solveOptions.search_dec_deg);
    else
        m_pStellarSolver->clearSearchPosition();
}

bool POAAstrometrySolver::fill_wcs_from_solution(imageWcs &wcs)
{
    FITSImage::Solution solution = m_pStellarSolver->getSolution();
    if(solution.pixscale <= 0)
        return false;

    // Convert field size from arcminutes to pixels with the solved pixel scale.
    double width_pixels = (solution.fieldWidth * 60.0) / solution.pixscale;
    double height_pixels = (solution.fieldHeight * 60.0) / solution.pixscale;

    wcs.center_ra = solution.ra;
    wcs.center_dec = solution.dec;
    wcs.img_width_arcmin = solution.fieldWidth;
    wcs.img_height_arcmin = solution.fieldHeight;
    wcs.center_x = width_pixels / 2.0;
    wcs.center_y = height_pixels / 2.0;
    wcs.pixel_scale_arcsec = solution.pixscale;
    wcs.rotation_angle_deg = solution.orientation;
    wcs.parity = (solution.parity == FITSImage::NEGATIVE) ? -1 : 1;
    wcs.stars_num = m_pStellarSolver->getNumStarsFound();
    wcs.match_quads_num = m_pStellarSolver->getMatchQuadsFound();
    wcs.has_linear_wcs = false;
    wcs.crpix1 = 0.0;
    wcs.crpix2 = 0.0;
    wcs.crval1 = 0.0;
    wcs.crval2 = 0.0;
    wcs.cd1_1 = 0.0;
    wcs.cd1_2 = 0.0;
    wcs.cd2_1 = 0.0;
    wcs.cd2_2 = 0.0;

    if(m_pStellarSolver->hasWCSData())
    {
        WCSData::LinearWCS linearWcs;
        WCSData wcsData = m_pStellarSolver->getWCSData();
        if(wcsData.getLinearWCS(linearWcs))
        {
            wcs.has_linear_wcs = true;
            wcs.crpix1 = linearWcs.crpix1;
            wcs.crpix2 = linearWcs.crpix2;
            wcs.crval1 = linearWcs.crval1;
            wcs.crval2 = linearWcs.crval2;
            wcs.cd1_1 = linearWcs.cd1_1;
            wcs.cd1_2 = linearWcs.cd1_2;
            wcs.cd2_1 = linearWcs.cd2_1;
            wcs.cd2_2 = linearWcs.cd2_2;
            wcs.center_x = linearWcs.crpix1;
            wcs.center_y = linearWcs.crpix2;
            wcs.center_ra = linearWcs.crval1;
            wcs.center_dec = linearWcs.crval2;
        }
    }

    return true;
}
