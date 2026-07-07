/***************************************************************************
                          dms.cpp  -  K Desktop Planetarium
                             -------------------
    begin                : Sun Feb 11 2001
    copyright            : (C) 2001 by Jason Harris
    email                : jharris@30doradus.org
 ***************************************************************************/

/***************************************************************************
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 ***************************************************************************/
//Qt Includes
//#include <QLocale>
//#include <QRegularExpression>
#include <locale>
#include <algorithm>
#include <string>
#include <sstream>
#include <iomanip>  // 用于格式化（补零、小数位数）
#include <cmath>    // std::abs
#include <vector>

//Project Includes
#include "dms.h"

#ifdef COUNT_DMS_SINCOS_CALLS
long unsigned dms::dms_constructor_calls         = 0;
long unsigned dms::dms_with_sincos_called        = 0;
long unsigned dms::trig_function_calls           = 0;
long unsigned dms::redundant_trig_function_calls = 0;
double dms::seconds_in_trig                      = 0;
#endif

void dms::setD(const int &d, const int &m, const int &s, const int &ms)
{
    D = (double)abs(d) + ((double)m + ((double)s + (double)ms / 1000.) / 60.) / 60.;
    if (d < 0)
    {
        D = -1.0 * D;
    }
#ifdef COUNT_DMS_SINCOS_CALLS
    m_cosDirty = m_sinDirty = true;
#endif
}

void dms::setH(const int &h, const int &m, const int &s, const int &ms)
{
    D = 15.0 * ((double)abs(h) + ((double)m + ((double)s + (double)ms / 1000.) / 60.) / 60.);
    if (h < 0)
    {
        D = -1.0 * D;
    }
#ifdef COUNT_DMS_SINCOS_CALLS
    m_cosDirty = m_sinDirty = true;
#endif
}

std::string removeSpecialChars(std::string str) {
    std::string result;
    for (size_t i = 0; i < str.size();) {
        // 跳过 UTF-8 的 °（0xC2 0xB0）
        if (i+1 < str.size() && str[i] == 0xC2 && str[i+1] == 0xB0) {
            i += 2;
        }
        // 跳过 h/d/m/s/'/"
        else if (str[i] == 'h' || str[i] == 'd' || str[i] == 'm' || str[i] == 's' || str[i] == '\'' || str[i] == '"') {
            i += 1;
        }
        // 保留其他字符
        else {
            result += str[i];
            i += 1;
        }
    }
    return result;
}

bool dms::setFromString(const std::string &str, bool isDeg)
{
    int d(0), m(0);
    double s(0.0);
    bool checkValue(false), badEntry(false), negative(false);
    std::string entry = str;
    size_t start = entry.find_first_not_of(" \t\n\r\f\v");
    // 找到最后一个非空白字符的位置
    size_t end = entry.find_last_not_of(" \t\n\r\f\v");
    // 处理全空白的情况，否则截取有效子串
    entry = (start == std::string::npos) ? "" : entry.substr(start, end - start + 1);

    entry = removeSpecialChars(entry);

    //Account for localized decimal-point settings
    //QString::toDouble() requires that the decimal symbol is "."
    //entry.replace(QLocale().decimalPoint(), ".");
    std::locale loc; // 默认构造 = 当前系统区域设置（等效 QLocale()）
    const char decimal_point = std::use_facet<std::numpunct<char>>(loc).decimal_point();

    // 步骤2：替换字符串中所有小数点字符为 '.'（等效 Qt 的 replace）
    if (decimal_point != '.') { // 避免无意义的替换（小数点已是 '.' 时跳过）
        std::replace(entry.begin(), entry.end(), decimal_point, '.');
    }

    //empty entry returns false
    if (entry.empty())
    {
        dms::setD(NaN::d);
        return false;
    }

    //try parsing a simple integer
    //d = entry.toInt(&checkValue);
    try {
        // 核心：字符串转整数
        d = std::stoi(entry);
        // 转换成功，标记 checkValue 为 true
        checkValue = true;
    } catch (const std::invalid_argument&) {
        // 捕获「非数字字符串」错误（比如 entry = "abc"）
        checkValue = false;
        d = 0;
    } catch (const std::out_of_range&) {
        // 捕获「数值超出 int 范围」错误（比如 entry = "123456789012345"）
        checkValue = false;
        d = 0;
    }
    if (checkValue)
    {
        if (isDeg)
            dms::setD(d, 0, 0);
        else
            dms::setH(d, 0, 0);
        return true;
    }

    //try parsing a simple double
    double x;
    try {
        // 核心：字符串转 double
        x = std::stod(entry);
        checkValue = true; // 转换成功
    } catch (const std::invalid_argument&) {
        // 非数字字符串（如 "abc"、"123a45"）
        checkValue = false;
        x = 0.0;
    } catch (const std::out_of_range&) {
        // 数值超出 double 范围（极少见，double 范围极宽）
        checkValue = false;
        x = 0.0;
    }
    if (checkValue)
    {
        if (isDeg)
            dms::setD(x);
        else
            dms::setH(x);
        return true;
    }

    //try parsing multiple fields.
    std::vector<std::string> fields;

    //check for colon-delimiters or space-delimiters

//    if (entry.contains(':'))
//        fields = entry.split(':', QString::SkipEmptyParts);
//    else
//        fields = entry.split(' ', QString::SkipEmptyParts);
    if (entry.find(':') != std::string::npos) {
            // 内联按 : 分割
            std::string tmp;
            for (char c : entry) {
                if (c == ':') {
                    if (!tmp.empty()) { fields.push_back(tmp); tmp.clear(); }
                } else { tmp += c; }
            }
            if (!tmp.empty()) fields.push_back(tmp);
        } else {
            // 内联按空格分割
            std::string tmp;
            for (char c : entry) {
                if (std::isspace(static_cast<unsigned char>(c))) {
                    if (!tmp.empty()) { fields.push_back(tmp); tmp.clear(); }
                } else { tmp += c; }
            }
            if (!tmp.empty()) fields.push_back(tmp);
        }

    //anything with one field is invalid!
    if (fields.size() == 1)
    {
        dms::setD(NaN::d);
        return false;
    }

    //If two fields we will add a third one, and then parse with
    //the 3-field code block. If field[1] is an int, add a third field equal to "0".
    //If field[1] is a double, convert it to integer arcmin, and convert
    //the remainder to integer arcsec
    //If field[1] is neither int nor double, return false.
    if (fields.size() == 2)
    {
        try {
            // 核心：字符串转整数
            m = std::stoi(fields[1]);
            // 转换成功，标记 checkValue 为 true
            checkValue = true;
        } catch (const std::invalid_argument&) {
            // 捕获「非数字字符串」错误（比如 entry = "abc"）
            checkValue = false;
            m = 0;
        } catch (const std::out_of_range&) {
            // 捕获「数值超出 int 范围」错误（比如 entry = "123456789012345"）
            checkValue = false;
            m = 0;
        }
        if (checkValue)
            fields.push_back("0");
        else
        {
            double mx ;
            try {
                // 核心：字符串转整数
                mx = std::stod(fields[1]);
                // 转换成功，标记 checkValue 为 true
                checkValue = true;
            } catch (const std::invalid_argument&) {
                // 捕获「非数字字符串」错误（比如 entry = "abc"）
                checkValue = false;
                mx = 0;
            } catch (const std::out_of_range&) {
                // 捕获「数值超出 int 范围」错误（比如 entry = "123456789012345"）
                checkValue = false;
                mx = 0;
            }
            if (checkValue)
            {
                fields[1] = std::to_string(int(mx));
                fields.push_back(std::to_string(int(60.0 * (mx - int(mx)))));
            }
            else
            {
                dms::setD(NaN::d);
                return false;
            }
        }
    }

    //Now have (at least) three fields ( h/d m s );
    //we can ignore anything after 3rd field
    if (fields.size() >= 3)
    {
        //See if first two fields parse as integers, and third field as a double

        //d = fields[0].toInt(&checkValue);
        try {
            // 核心：字符串转整数
            d = std::stoi(fields[0]);
            // 转换成功，标记 checkValue 为 true
            checkValue = true;
        } catch (const std::invalid_argument&) {
            // 捕获「非数字字符串」错误（比如 entry = "abc"）
            checkValue = false;
            d = 0;
        } catch (const std::out_of_range&) {
            // 捕获「数值超出 int 范围」错误（比如 entry = "123456789012345"）
            checkValue = false;
            d = 0;
        }
        if (!checkValue)
            badEntry = true;
        //m = fields[1].toInt(&checkValue);
        try {
            // 核心：字符串转整数
            m = std::stoi(fields[1]);
            // 转换成功，标记 checkValue 为 true
            checkValue = true;
        } catch (const std::invalid_argument&) {
            // 捕获「非数字字符串」错误（比如 entry = "abc"）
            checkValue = false;
            m = 0;
        } catch (const std::out_of_range&) {
            // 捕获「数值超出 int 范围」错误（比如 entry = "123456789012345"）
            checkValue = false;
            m = 0;
        }
        if (!checkValue)
            badEntry = true;
        //s = fields[2].toDouble(&checkValue);
        try {
            // 核心：字符串转整数
            s = std::stod(fields[2]);
            // 转换成功，标记 checkValue 为 true
            checkValue = true;
        } catch (const std::invalid_argument&) {
            // 捕获「非数字字符串」错误（比如 entry = "abc"）
            checkValue = false;
            s = 0;
        } catch (const std::out_of_range&) {
            // 捕获「数值超出 int 范围」错误（比如 entry = "123456789012345"）
            checkValue = false;
            s = 0;
        }
        if (!checkValue)
            badEntry = true;

        //Special case: If first field is "-0", store the negative sign.
        //(otherwise it gets dropped)
        if (fields[0].at(0) == '-' && d == 0)
            negative = true;
    }

    if (!badEntry)
    {
        double D = (double)abs(d) + (double)abs(m) / 60. + (double)fabs(s) / 3600.;

        if (negative || d < 0 || m < 0 || s < 0)
        {
            D = -1.0 * D;
        }

        if (isDeg)
        {
            dms::setD(D);
        }
        else
        {
            dms::setH(D);
        }
    }
    else
    {
        dms::setD(NaN::d);
        return false;
    }

    return true;
}

int dms::arcmin(void) const
{
    if (std::isnan(D))
        return 0;

    int am = int(float(60.0 * (fabs(D) - abs(degree()))));
    if (D < 0.0 && D > -1.0) //angle less than zero, but greater than -1.0
    {
        am = -1 * am; //make minute negative
    }
    return am; // Warning: Will return 0 if the value is NaN
}

int dms::arcsec(void) const
{
    if (std::isnan(D))
        return 0;

    int as = int(float(60.0 * (60.0 * (fabs(D) - abs(degree())) - abs(arcmin()))));
    //If the angle is slightly less than 0.0, give ArcSec a neg. sgn.
    if (degree() == 0 && arcmin() == 0 && D < 0.0)
    {
        as = -1 * as;
    }
    return as; // Warning: Will return 0 if the value is NaN
}

int dms::marcsec(void) const
{
    if (std::isnan(D))
        return 0;

    int as = int(float(1000.0 * (60.0 * (60.0 * (fabs(D) - abs(degree())) - abs(arcmin())) - abs(arcsec()))));
    //If the angle is slightly less than 0.0, give ArcSec a neg. sgn.
    if (degree() == 0 && arcmin() == 0 && arcsec() == 0 && D < 0.0)
    {
        as = -1 * as;
    }
    return as; // Warning: Will return 0 if the value is NaN
}

int dms::minute(void) const
{
    int hm = int(float(60.0 * (fabs(Hours()) - abs(hour()))));
    if (Hours() < 0.0 && Hours() > -1.0) //angle less than zero, but greater than -1.0
    {
        hm = -1 * hm; //make minute negative
    }
    return hm; // Warning: Will return 0 if the value is NaN
}

int dms::second(void) const
{
    int hs = int(float(60.0 * (60.0 * (fabs(Hours()) - abs(hour())) - abs(minute()))));
    if (hour() == 0 && minute() == 0 && Hours() < 0.0)
    {
        hs = -1 * hs;
    }
    return hs; // Warning: Will return 0 if the value is NaN
}

int dms::msecond(void) const
{
    int hs = int(float(1000.0 * (60.0 * (60.0 * (fabs(Hours()) - abs(hour())) - abs(minute())) - abs(second()))));
    if (hour() == 0 && minute() == 0 && second() == 0 && Hours() < 0.0)
    {
        hs = -1 * hs;
    }
    return hs; // Warning: Will return 0 if the value is NaN
}

const dms dms::reduce(void) const
{
    if (std::isnan(D))
        return dms(0);

    return dms(D - 360.0 * floor(D / 360.0));
}

const dms dms::deltaAngle(dms angle) const
{
    double angleDiff = D - angle.Degrees();

    // Put in the range of [-360,360]
    while (angleDiff > 360)
        angleDiff -= 360;
    while (angleDiff < -360)
        angleDiff += 360;
    // angleDiff in the range [180,360]
    if (angleDiff > 180)
        return dms(360 - angleDiff);
    // angleDiff in the range [-360,-180]
    else if (angleDiff < -180)
        return dms(-(360 + angleDiff));
    // angleDiff in the range [-180,180]
    else
        return dms(angleDiff);
}

const std::string dms::toDMSString(const bool forceSign, const bool machineReadable, const bool highPrecision) const
{
    char pm(' ');
    const char zero = '0';
    int dd = abs(degree());
    int dm = abs(arcmin());
    int ds = abs(arcsec());    

    if (Degrees() < 0.0)
        pm = '-';
    else if (forceSign && Degrees() > 0.0)
        pm = '+';

    if (machineReadable)
        {
            std::ostringstream oss;
            oss << pm
                << std::setw(2) << std::setfill(zero) << dd  // 补零到2位，对应 arg(dd,2,10,'0')
                << ":"
                << std::setw(2) << std::setfill(zero) << dm
                << ":"
                << std::setw(2) << std::setfill(zero) << ds;
            return oss.str();
        }

    if (highPrecision)
       {
           double sec = arcsec() + marcsec() / 1000.0;
           std::ostringstream oss;

           // 可选：启用本地化小数点（对应 Qt 的 %L，比如德语系统显示 , 而非 .）
           // oss.imbue(std::locale(""));

           oss << pm
               << std::setw(2) << std::setfill(zero) << dd << "° "  // ° 是 UTF-8 字符，不支持则换为 "d"
               << std::setw(2) << std::setfill(zero) << dm << "' "   // 单引号替代分符号 ′
               << std::fixed << std::setprecision(2)                // 2位小数，对应 arg(sec,2,'f',2,'0')
               << std::setw(5) << std::setfill(zero) << sec << "\"";// 总宽度5（含小数点），补零
           return oss.str();
       }

       // 3. 普通格式（整数秒）：基础格式化
       std::ostringstream oss;
       oss << pm
           << std::setw(2) << std::setfill(zero) << dd << "° "
           << std::setw(2) << std::setfill(zero) << dm << "' "
           << std::setw(2) << std::setfill(zero) << ds << "\"";
       return oss.str();

#if 0
    if (!machineReadable && dd < 10)
    {
        if (highPrecision)
        {
            double sec = arcsec() + marcsec() / 1000.;
            return dummy.sprintf("%c%1d%c %02d\' %05.2f\"", pm, dd, 176, dm, sec);
        }

        return dummy.sprintf("%c%1d%c %02d\' %02d\"", pm, dd, 176, dm, ds);
    }

    if (!machineReadable && dd < 100)
    {
        if (highPrecision)
        {
            double sec = arcsec() + marcsec() / 1000.;
            return dummy.sprintf("%c%2d%c %02d\' %05.2f\"", pm, dd, 176, dm, sec);
        }

        return dummy.sprintf("%c%2d%c %02d\' %02d\"", pm, dd, 176, dm, ds);
    }
    if (machineReadable && dd < 100)
        return dummy.sprintf("%c%02d:%02d:%02d", pm, dd, dm, ds);

    if (!machineReadable)
    {
        if (highPrecision)
        {
            double sec = arcsec() + marcsec() / 1000.;
            return dummy.sprintf("%c%3d%c %02d\' %05.2f\"", pm, dd, 176, dm, sec);
        }
        else
            return dummy.sprintf("%c%3d%c %02d\' %02d\"", pm, dd, 176, dm, ds);
    }
    else
        return dummy.sprintf("%c%03d:%02d:%02d", pm, dd, dm, ds);
#endif
}

const std::string dms::toHMSString(const bool machineReadable, const bool highPrecision) const
{
    const char zero = '0';
    if (machineReadable)
        {
            std::ostringstream oss;
            oss << std::setw(2) << std::setfill(zero) << hour()   // 补零到2位，对应 arg(hour(),2,10,'0')
                << ":"
                << std::setw(2) << std::setfill(zero) << minute()
                << ":"
                << std::setw(2) << std::setfill(zero) << second();
            return oss.str();
        }

        // 2. 高精度格式（含2位小数的秒）：对应 QString("%1h %2m %L3s").arg(...)
        if (highPrecision)
        {
            double sec = second() + msecond() / 1000.0;
            std::ostringstream oss;

            // 可选：启用本地化小数点（对应 Qt 的 %L，比如德语系统显示 , 而非 .）
            // oss.imbue(std::locale(""));

            oss << std::setw(2) << std::setfill(zero) << hour() << "h "
                << std::setw(2) << std::setfill(zero) << minute() << "m "
                << std::fixed << std::setprecision(2)                // 2位小数，对应 arg(sec,2,'f',2,'0')
                << std::setw(5) << std::setfill(zero) << sec << "s"; // 总宽度5（含小数点），补零
            return oss.str();
        }

        // 3. 普通格式（整数秒）：对应 QString("%1h %2m %3s").arg(...)
        std::ostringstream oss;
        oss << std::setw(2) << std::setfill(zero) << hour() << "h "
            << std::setw(2) << std::setfill(zero) << minute() << "m "
            << std::setw(2) << std::setfill(zero) << second() << "s";
        return oss.str();

#if 0
    QString dummy;
    if (!machineReadable)
    {
        if (highPrecision)
        {
            double sec = second() + msecond() / 1000.;
            return dummy.sprintf("%02dh %02dm %05.2f", hour(), minute(), sec);
        }
        else
            return dummy.sprintf("%02dh %02dm %02ds", hour(), minute(), second());
    }
    else
        return dummy.sprintf("%02d:%02d:%02d", hour(), minute(), second());
#endif
}

dms dms::fromString(const std::string &st, bool deg)
{
    dms result;
    result.setFromString(st, deg);
    return result;
    //bool ok( false );

    //ok = result.setFromString( st, deg );

    //	if ( ok )
    //return result;
    //	else {
    //		kDebug() << i18n( "Could Not Set Angle from string: " ) << st;
    //		return result;
    //	}
}

void dms::reduceToRange(enum dms::AngleRanges range)
{
    if (std::isnan(D))
        return;

    switch (range)
    {
        case MINUSPI_TO_PI:
            D -= 360. * floor((D + 180.) / 360.);
            break;
        case ZERO_TO_2PI:
            D -= 360. * floor(D / 360.);
    }
}
