#ifndef WCSDATA_H
#define WCSDATA_H

//Qt Includes
//#include <QPointF>
//#include <QList>

//Astrometry.net Includes
extern "C" {
#include "sip.h"
}

//Project Includes
#include "structuredefinitions.h"

#include <list>

struct PointF {
    float x;
    float y;

    PointF(float x_ = 0.0f, float y_ = 0.0f) : x(x_), y(y_) {}

    // C++ 扩展：模拟 QPointF 的常用方法
    float rx() const { return x; }       // 等效 QPointF::rx()
    float ry() const { return y; }       // 等效 QPointF::ry()
    void setX(float x_) { x = x_; }      // 等效 QPointF::setX()
    void setY(float y_) { y = y_; }      // 等效 QPointF::setY()
};

class WCSData
{
public:
    struct LinearWCS
    {
        bool valid = false;
        double crpix1 = 0.0;
        double crpix2 = 0.0;
        double crval1 = 0.0;
        double crval2 = 0.0;
        double cd1_1 = 0.0;
        double cd1_2 = 0.0;
        double cd2_1 = 0.0;
        double cd2_2 = 0.0;
        double image_width = 0.0;
        double image_height = 0.0;
    };

    struct wcsprm *m_wcs; // This is a struct used by wcslib for wcs info loaded from a file

    WCSData();
    WCSData(sip_t internal_wcs, int downsample);
    WCSData(int nwcs, wcsprm *wcs, int downsample);

    /**
     * @brief pixelToWCS converts the image X, Y Pi
     * xel coordinates to RA, DEC sky coordinates using the WCS data
     * @param pixelPoint The X, Y coordinate in pixels
     * @param skyPoint The RA, DEC coordinates
     * @return A boolean to say whether it succeeded, true means it did
     */
    bool pixelToWCS(const PointF &pixelPoint, FITSImage::wcs_point &skyPoint);

    /**
     * @brief wcsToPixel converts the RA, DEC sky coordinates to image X, Y Pixel coordinates using the WCS data
     * @param skyPoint The RA, DEC coordinates
     * @param pixelPoint The X, Y coordinate in pixels
     * @return A boolean to say whether it succeeded, true means it did
     */
    bool wcsToPixel(const FITSImage::wcs_point &skyPoint, PointF &pixelPoint);

    /**
     * @brief appendStarsRAandDEC attaches the RA and DEC information to a star list
     * @param stars is the star list to process
     * @return true if it was successful
     */
    bool appendStarsRAandDEC(std::list<FITSImage::Star> &stars);

    bool getLinearWCS(LinearWCS &out) const;

private:

    bool hasWCS = false;
    int d = 1;  // This is to correct for any downsampling that took place in the solution.

    bool internalWCS = true; // This determines which type of WCS Data we have

    //  This is for the Internal Solver's WCS data
    sip_t wcs;  // This is an astrometry.net internal data structure for WCS

    int m_nwcs = 0;                  // This is a number associated with wcsinfo
   // wcsprm *m_wcs {nullptr};    // This is a struct used by wcslib for wcs info loaded from a file

};

#endif // WCSDATA_H
