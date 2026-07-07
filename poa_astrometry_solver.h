#ifndef POA_ASTROMETRY_SOLVER_H
#define POA_ASTROMETRY_SOLVER_H

#include <memory>
#include <string>
#include <vector>

class StellarSolver;

class POAAstrometrySolver
{
public:
    enum class ScaleUnit
    {
        DegWidth,
        ArcminWidth,
        ArcsecPerPixel,
        FocalMm
    };

    struct imageWcs
    {
        double center_x = 0.0;
        double center_y = 0.0;
        double center_ra = 0.0;
        double center_dec = 0.0;
        double rotation_angle_deg = 0.0;
        double pixel_scale_arcsec = 0.0;
        double img_width_arcmin = 0.0;
        double img_height_arcmin = 0.0;
        bool has_linear_wcs = false;
        double crpix1 = 0.0;
        double crpix2 = 0.0;
        double crval1 = 0.0;
        double crval2 = 0.0;
        double cd1_1 = 0.0;
        double cd1_2 = 0.0;
        double cd2_1 = 0.0;
        double cd2_2 = 0.0;
        int parity = 0;
        int stars_num = 0;
        int match_quads_num = 0;
    };

    struct SolveResult {
        int selected_stars_num=0;
        int match_quads_num=0;
        double CRPIX1=0.0, CRPIX2=0.0;
        double CRVAL1=0.0, CRVAL2=0.0;
        double CDELT1=0.0, CDELT2=0.0;
        double CROTA1=0.0, CROTA2=0.0;
        double SECPIX1 = 0.0, SECPIX2 = 0.0;
        double CD1_1=0.0, CD1_2=0.0, CD2_1=0.0, CD2_2=0.0;
    };

    struct ImageParas{
        int width = 0;
        int height = 0;
        int bit_depth = 16;
        int channels = 1;
    };

    struct  SolveOptions
    {
        // 星点提取阶段最多保留的初始候选星数量。
        // 值越大越不容易漏掉有效星点，但星点排序和后续处理会更慢。
        int initial_keep = 5000;

        // 最终提交给 astrometry.net 进行四边形匹配的最亮星点数量。
        // 减小可提高匹配速度，但过小可能导致少星图像板解失败。
        int keep_stars = 100;

        // 单次板解允许使用的最长时间，单位为秒。
        int solver_time_limit_sec = 120;

        // 一个目标至少需要占据的像素面积，小于该面积的亮点会被忽略。
        // 增大可过滤噪点，过大可能过滤掉真实的小星点。
        double min_area = 10.0;

        // 星点检测阈值相对于背景噪声的倍数。
        // 值越大，检测条件越严格，提取的星点通常越少。
        double threshold_bg_multiple = 2.0;

        // 星点允许的最大长短轴比例 a/b，用于过滤拖线或畸变严重的星点。
        // 设为 1.5 表示长轴最多约为短轴的 1.5 倍。
        double max_ellipse = 1.5;

        // 图像降采样倍数。1 表示使用原始分辨率，2 表示宽高各缩小为一半。
        // 降采样通常可提高大图板解速度，但会损失小星点。
        int downsample = 1;

        // 是否让 StellarSolver 根据图像尺寸自动选择降采样倍数。
        // 开启时，downsample 可能会被自动计算值替代。
        bool auto_downsample = true;

        // 是否启用多个 solver 并行尝试不同尺度或星点深度。
        // 并行不一定总是更快，实际效果取决于 CPU、索引数量和搜索范围。
        bool use_multi_thread = false;

        // 是否让单个 astrometry engine 同时把多个 index 加载到内存。
        // 会增加内存占用；index 较多时不一定能提高速度。
        bool load_indexes_in_parallel = true;

        // 是否限制图像尺度。开启后可显著减少参与匹配的 index 和搜索范围。
        bool use_scale = false;

        // 尺度搜索下限，单位由 scale_unit 指定。
        double scale_low = 0.0;

        // 尺度搜索上限，必须大于 scale_low。
        double scale_high = 0.0;

        // scale_low 和 scale_high 的单位，默认是角秒/像素。
        ScaleUnit scale_unit = ScaleUnit::ArcsecPerPixel;

        // 是否限制搜索天区。开启后只在指定 RA/Dec 周围搜索。
        bool use_position = false;

        // 搜索中心赤经，单位为度，范围通常为 [0, 360)。
        double search_ra_deg = 0.0;

        // 搜索中心赤纬，单位为度，范围为 [-90, 90]。
        double search_dec_deg = 0.0;

        // 以搜索中心为圆心的搜索半径，单位为度。
        double search_radius_deg = 15;

        // 是否根据图像视场角预先筛选 index files。
        // 开启后，只把 skymark 直径范围与目标范围重叠的 index 交给 StellarSolver。
        bool use_index_fov_filter = false;

        // 图像横向视场，单位为角分。
        double fov_width_arcmin = 0.0;

        // 图像纵向视场，单位为角分。
        double fov_height_arcmin = 0.0;

        // 最小 skymark 直径占图像较短边视场的比例。
        // astrometry.net 官方建议通常从图像尺寸的约 10% 开始。
        double index_skymark_low_fraction = 0.10;

        // 最大 skymark 直径占图像较大边视场的比例。
        // astrometry.net 官方建议通常不超过图像尺寸的 100%。
        double index_skymark_high_fraction = 1.00;

        // 是否预先扫描 index 目录并缓存文件路径。
        // 开启可避免重复扫描目录，但如果缓存全部 index，仍可能增加 engine 初始化开销。
        bool cache_index_files = false;

        // 只使用指定的 index series，例如 4108；-1 表示不限制 series。
        int index_to_use = -1;

        // 只使用指定的 healpix 分区；-1 表示不限制。
        // 通常只有已知大致天区并了解 index 文件命名规则时才设置。
        int healpix_to_use = -1;
    };

public:
    POAAstrometrySolver();
    ~POAAstrometrySolver();
    POAAstrometrySolver(const POAAstrometrySolver &) = delete;
    POAAstrometrySolver &operator=(const POAAstrometrySolver &) = delete;
    POAAstrometrySolver(POAAstrometrySolver &&) = delete;
    POAAstrometrySolver &operator=(POAAstrometrySolver &&) = delete;

    // Solve from an image file path.
    bool SolveImage(const std::string &path, imageWcs &wcs);

    // Solve directly from a camera image buffer.
    bool SolveImage(unsigned char const *image, const ImageParas &img_paras, imageWcs &wcs);

    SolveResult GetSloverWcsResult(const imageWcs &wcs);

    void OutputWCSInformation(const SolveResult &result);

    void set_db_path(std::string const &db_path);
    std::string get_db_path() const;

    void set_solve_options(const SolveOptions &options);
    const SolveOptions &get_solve_options() const;
    void set_search_position(double ra_deg, double dec_deg, double radius_deg = 5.0);
    void clear_search_position();
    void set_search_scale(double low, double high, ScaleUnit unit = ScaleUnit::ArcsecPerPixel);
    void clear_search_scale();
    void set_index_filter_by_fov(double fov_width_arcmin, double fov_height_arcmin,
                                 double low_fraction = 0.10, double high_fraction = 1.00);
    void clear_index_filter();
    const std::vector<std::string> &get_selected_index_files() const;

    double normalize_angle_to_0_360(double angle);
    double normalize_angle_to_180(double angle_deg);
private:
    void refresh_index_files();
    void configure_solver_for_image();
    bool fill_wcs_from_solution(imageWcs &wcs);

    std::unique_ptr<StellarSolver> m_pStellarSolver;

    std::string db_path = "./astrometry";
    SolveOptions m_solveOptions;
    std::vector<std::string> m_indexFiles;
};

#endif // POA_ASTROMETRY_SOLVER_H
