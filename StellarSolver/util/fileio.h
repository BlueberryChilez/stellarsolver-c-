#ifndef FILEIO_H
#define FILEIO_H

//Qt Includes


//CFitsio Includes
#include "fitsio.h"

//KStars related includes
//#include "stretch.h"
#include "math.h"
#include "dms.h"
#include "bayer.h"
#include <list>
#include <variant>

//Project Includes
#include "parameters.h"
#include "structuredefinitions.h"
#include "sep.h"

class fileio
{
public:
    /** Structure to hold FITS Header records */
    typedef struct
    {
        std::string key;      /** FITS Header Key */
        std::variant<int, double, std::string> value;   /** FITS Header Value */
        std::string comment;  /** FITS Header Comment, if any */
    } Record;


    fileio();
    ~fileio();
    void deleteImageBuffer();
    bool logToSignal = false;
    bool loadImage(const std::string& fileName);
    bool loadImageBufferOnly(const std::string& fileName);
    bool loadFits(const std::string& fileName);
    bool parseHeader();
    bool saveAsFITS(const std::string& fileName, FITSImage::Statistic &imageStats, uint8_t *m_ImageBuffer, FITSImage::Solution solution, const std::list<Record> &records, bool hasSolution);
    bool loadOtherFormat(const std::string& fileName);
    bool checkDebayer();
    bool debayer();
    bool debayer_8bit();
    bool debayer_16bit();
    bool getSolverOptionsFromFITS();

    bool position_given = false;
    double ra;
    double dec;

    bool scale_given = false;
    double scale_low;
    double scale_high;
    SSolver::ScaleUnits scale_units;

    bool imageBufferTaken = false;
    uint8_t *getImageBuffer();
    const uint8_t *getImageBufferView() const;

    FITSImage::Statistic getStats(){
        return stats;
    }

    const std::list<Record> &getRecords() const
    {
        return m_HeaderRecords;
    }

    void setRecords(std::list<Record> &records)
    {
        m_HeaderRecords = records;
    }

//    QImage getRawQImage()
//    {
//        return rawImage;
//    }

private:
    std::string file;
    fitsfile *fptr { nullptr };
    FITSImage::Statistic stats;
    std::list<Record> m_HeaderRecords;
    /// Generic data image buffer
    uint8_t *m_ImageBuffer { nullptr };
    /// Above buffer size in bytes
    uint32_t m_ImageBufferSize { 0 };
    bool justLoadBuffer = false;
    //StretchParams stretchParams;
    BayerParams debayerParams;
    void logIssue(const std::string& messsage);

    //QImage rawImage;
    void generateQImage();

};

#endif // FILEIO_H
