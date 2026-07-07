//Project Includes
#include "wcsdata.h"

//WCSLib Includes
#include <wcs.h>
#include <wcshdr.h>
#include <wcsfix.h>

#include <cmath>

//Astrometry.net includes
extern "C" {
#include "astrometry/starutil.h"
}

WCSData::WCSData()
{
    hasWCS = false;
}

WCSData::WCSData(sip_t internal_wcs, int downsample)
{
    internalWCS = true;
    hasWCS = true;
    wcs = internal_wcs;
    d = downsample;
}

WCSData::WCSData(int nwcs, wcsprm *wcs, int downsample)
{
    internalWCS = false;
    hasWCS = true;
    m_nwcs = nwcs;
    m_wcs = wcs;
    d = downsample;
}

bool WCSData::pixelToWCS(const PointF &pixelPoint, FITSImage::wcs_point &skyPoint)
{
    if(!hasWCS)
        return false;
    if(internalWCS)
    {
        double ra;
        double dec;
        sip_pixelxy2radec(&wcs, pixelPoint.rx() / d, pixelPoint.ry() / d, &ra, &dec);
        skyPoint.ra = ra;
        skyPoint.dec = dec;
        return true;
    }

    else{
        double imgcrd[2], phi, pixcrd[2], theta, world[2];
        int stat[2];
        pixcrd[0] = pixelPoint.rx();
        pixcrd[1] = pixelPoint.ry();
        if(wcsp2s(m_wcs, 1, 2, &pixcrd[0], &imgcrd[0], &phi, &theta, &world[0], &stat[0]) != 0)
            return false;
        skyPoint.ra = world[0];
        skyPoint.dec = world[1];
        return true;
    }
}


bool WCSData::wcsToPixel(const FITSImage::wcs_point &skyPoint, PointF &pixelPoint)
{
    if(!hasWCS)
        return false;
    if(internalWCS)
    {
        double x;
        double y;
        if(sip_radec2pixelxy(&wcs, skyPoint.ra, skyPoint.dec, &x, &y) != TRUE)
            return false;
        pixelPoint.setX(x);
        pixelPoint.setY(y);
        return true;
    }
    else
    {
        double imgcrd[2], worldcrd[2], pixcrd[2], phi[2], theta[2];
        int stat[2];
        worldcrd[0] = skyPoint.ra;
        worldcrd[1] = skyPoint.dec;
        if(wcss2p(m_wcs, 1, 2, &worldcrd[0], &phi[0], &theta[0], &imgcrd[0], &pixcrd[0], &stat[0]) != 0)
            return false;
        pixelPoint.setX(pixcrd[0]);
        pixelPoint.setY(pixcrd[1]);
        return true;
    }
}

bool WCSData::appendStarsRAandDEC(std::list<FITSImage::Star> &stars)
{
    if(!hasWCS)
        return false;
    if(internalWCS)
    {
        for(auto &oneStar : stars)
        {
            double ra = HUGE_VAL;
            double dec = HUGE_VAL;
            sip_pixelxy2radec(&wcs, oneStar.x / d, oneStar.y / d, &ra, &dec);
            char rastr[32], decstr[32];
            ra2hmsstring(ra, rastr);
            dec2dmsstring(dec, decstr);
            oneStar.ra = ra;
            oneStar.dec = dec;
        }
        return true;
    }
    else
    {
        double imgcrd[2], phi = 0, pixcrd[2], theta = 0, world[2];
        int stat[2];

        for(auto &oneStar : stars)
        {
            pixcrd[0] = oneStar.x;
            pixcrd[1] = oneStar.y;
            if ((wcsp2s(m_wcs, 1, 2, &pixcrd[0], &imgcrd[0], &phi, &theta, &world[0], &stat[0])) != 0)
                return false;
            oneStar.ra = world[0];
            oneStar.dec = world[1];
        }

        return true;
    }
}

bool WCSData::getLinearWCS(LinearWCS &out) const
{
    out = LinearWCS();
    if(!hasWCS)
        return false;

    const double scale = (d > 0) ? static_cast<double>(d) : 1.0;
    if(internalWCS)
    {
        out.crpix1 = 0.5 + scale * (wcs.wcstan.crpix[0] - 0.5);
        out.crpix2 = 0.5 + scale * (wcs.wcstan.crpix[1] - 0.5);
        out.crval1 = wcs.wcstan.crval[0];
        out.crval2 = wcs.wcstan.crval[1];
        out.cd1_1 = wcs.wcstan.cd[0][0] / scale;
        out.cd1_2 = wcs.wcstan.cd[0][1] / scale;
        out.cd2_1 = wcs.wcstan.cd[1][0] / scale;
        out.cd2_2 = wcs.wcstan.cd[1][1] / scale;
        out.image_width = wcs.wcstan.imagew * scale;
        out.image_height = wcs.wcstan.imageh * scale;
        out.valid = std::isfinite(out.crpix1) && std::isfinite(out.crpix2) &&
                    std::isfinite(out.crval1) && std::isfinite(out.crval2) &&
                    std::isfinite(out.cd1_1) && std::isfinite(out.cd1_2) &&
                    std::isfinite(out.cd2_1) && std::isfinite(out.cd2_2);
        return out.valid;
    }

    if(m_wcs == nullptr)
        return false;

    if(m_wcs->naxis < 2 || m_wcs->crpix == nullptr || m_wcs->crval == nullptr)
        return false;

    out.crpix1 = m_wcs->crpix[0];
    out.crpix2 = m_wcs->crpix[1];
    out.crval1 = m_wcs->crval[0];
    out.crval2 = m_wcs->crval[1];

    if((m_wcs->altlin & 2) && m_wcs->cd != nullptr)
    {
        out.cd1_1 = m_wcs->cd[0];
        out.cd1_2 = m_wcs->cd[1];
        out.cd2_1 = m_wcs->cd[2];
        out.cd2_2 = m_wcs->cd[3];
    }
    else if(m_wcs->pc != nullptr && m_wcs->cdelt != nullptr)
    {
        out.cd1_1 = m_wcs->pc[0] * m_wcs->cdelt[0];
        out.cd1_2 = m_wcs->pc[1] * m_wcs->cdelt[0];
        out.cd2_1 = m_wcs->pc[2] * m_wcs->cdelt[1];
        out.cd2_2 = m_wcs->pc[3] * m_wcs->cdelt[1];
    }
    else
    {
        return false;
    }

    out.valid = std::isfinite(out.crpix1) && std::isfinite(out.crpix2) &&
                std::isfinite(out.crval1) && std::isfinite(out.crval2) &&
                std::isfinite(out.cd1_1) && std::isfinite(out.cd1_2) &&
                std::isfinite(out.cd2_1) && std::isfinite(out.cd2_2);
    return out.valid;
}

