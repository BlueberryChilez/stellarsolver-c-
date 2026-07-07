/*  AstrometryLogger, StellarSolver Intenal Library developed by Robert Lancaster, 2020

    This application is free software; you can redistribute it and/or
    modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation; either
    version 2 of the License, or (at your option) any later version.
*/

//Project Includes
#include "astrometrylogger.h"

AstrometryLogger::AstrometryLogger()
{
    //timeSinceLastOutput.start();
}

void AstrometryLogger::logFromAstrometry(char* text)
{
    if(text == nullptr)
        return;

    logText += text;
    updateLog();
}

EXPORT_C void logFromAstrometry(AstrometryLogger* astroLogger, char* text)
{
    return astroLogger->logFromAstrometry(text);
}

void AstrometryLogger::updateLog()
{
    if(readyToLog())
    {
        //timeSinceLastOutput.restart();
        logText = "";
    }
}

bool AstrometryLogger::readyToLog()
{
    return !logText.empty();
}
