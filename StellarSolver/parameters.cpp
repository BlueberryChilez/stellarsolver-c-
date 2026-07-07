//Qt Includes

//Project Includes
#include "parameters.h"


bool SSolver::Parameters::operator==(const Parameters& o)
{
    //We will skip the list name, since we want to see if the contents are the same.
    return  apertureShape == o.apertureShape &&
            kron_fact == o.kron_fact &&
            subpix == o.subpix &&
            r_min == o.r_min &&
            magzero == o.magzero &&
            minarea == o.minarea &&
            deblend_thresh == o.deblend_thresh &&
            deblend_contrast == o.deblend_contrast &&
            clean == o.clean &&
            clean_param == o.clean_param &&

            //These are StellarSolver paramet4ers used for the creation of the convolution filter
            convFilterType == o.convFilterType &&
            fwhm == o.fwhm &&

            //Option to partition star extraction in separate threads or not
            partition == o.partition &&

            threshold_offset == o.threshold_offset &&
            threshold_bg_multiple == o.threshold_bg_multiple &&

            //StellarSolver Star Filter Settings
            maxSize == o.maxSize &&
            minSize == o.minSize &&
            maxEllipse == o.maxEllipse &&
            initialKeep == o.initialKeep &&
            keepNum == o.keepNum &&
            removeBrightest == o.removeBrightest &&
            removeDimmest == o.removeDimmest &&
            saturationLimit == o.saturationLimit &&

            //The setting for parallel thread solving
            multiAlgorithm == o.multiAlgorithm &&

            //Settings from the Astrometry Config file
            inParallel == o.inParallel &&
            solverTimeLimit == o.solverTimeLimit &&
            minwidth == o.minwidth &&
            maxwidth == o.maxwidth &&

            //Basic Astrometry settings
            resort == o.resort &&
            autoDownsample == o.autoDownsample &&
            downsample == o.downsample &&
            search_parity == o.search_parity &&
            search_radius == o.search_radius &&

            //Astrometry settings that determine when to keep solutions or keep searching for better solutions
            //They need to be turned into a qstring because they are sometimes very close but not exactly the same
            std::to_string(logratio_tosolve) == std::to_string(o.logratio_tosolve) &&
            std::to_string(logratio_tokeep) == std::to_string(o.logratio_tokeep) &&
            std::to_string(logratio_totune) == std::to_string(o.logratio_totune);
}

std::unordered_map<std::string, SSolver::Variant> SSolver::Parameters::convertToMap(const Parameters &params)
{
    std::unordered_map<std::string, SSolver::Variant> settingsMap;
    settingsMap["listName"] = Variant(params.listName);
    settingsMap["description"] = Variant(params.description);


    //These are to pass the parameters to the internal star extractor
    settingsMap["apertureShape"] = Variant(static_cast<int>(params.apertureShape));
    settingsMap["kron_fact"] = Variant(params.kron_fact);
    settingsMap["subpix"] = Variant(params.subpix);
    settingsMap["r_min"] = Variant(params.r_min);
    settingsMap["magzero"] = Variant(params.magzero);
    settingsMap["minarea"] = Variant(params.minarea);
    settingsMap["deblend_thresh"] = Variant(params.deblend_thresh);
    settingsMap["deblend_contrast"] = Variant(params.deblend_contrast);
    settingsMap["clean"] = Variant(params.clean);
    settingsMap["clean_param"] = Variant(params.clean_param);
    //This is a StellarSolver parameter used for the creation of the convolution filter
    settingsMap["convFilterType"] = Variant(static_cast<int>(params.convFilterType));
    settingsMap["fwhm"] = Variant(params.fwhm);

    //Option to partition star extraction in separate threads or not
    settingsMap["partition"] = Variant(params.partition);

    settingsMap["threshold_offset"] = Variant(params.threshold_offset);
    settingsMap["threshold_bg_multiple"] = Variant(params.threshold_bg_multiple);
    
    //StellarSolver Star Filter Settings
    settingsMap["maxSize"] = Variant(params.maxSize);
    settingsMap["minSize"] = Variant(params.minSize);
    settingsMap["maxEllipse"] = Variant(params.maxEllipse);
    settingsMap["initialKeep"] = Variant(params.initialKeep);
    settingsMap["keepNum"] = Variant(params.keepNum);
    settingsMap["removeBrightest"] = Variant(params.removeBrightest);
    settingsMap["removeDimmest"] = Variant(params.removeDimmest);
    settingsMap["saturationLimit"] = Variant(params.saturationLimit);

    //A setting specifig to StellarSovler for choosing the algorithm to use to solve with parallel threads.
    settingsMap["multiAlgo"] = Variant(static_cast<int>(params.multiAlgorithm));

    //Settings that usually get set by the Astrometry config file
    settingsMap["maxwidth"] = Variant(params.maxwidth);
    settingsMap["minwidth"] = Variant(params.minwidth);
    settingsMap["inParallel"] = Variant(params.inParallel);
    settingsMap["solverTimeLimit"] = Variant(params.solverTimeLimit);

    //Astrometry Basic Parameters
    settingsMap["resort"] = Variant(params.resort);
    settingsMap["autoDownsample"] = Variant(params.autoDownsample);
    settingsMap["downsample"] = Variant(params.downsample);
    settingsMap["search_radius"] = Variant(params.search_radius);

    //Astrometry settings that determine when to keep solutions or keep searching for better solutions
    settingsMap["logratio_tokeep"] = Variant(params.logratio_tokeep);
    settingsMap["logratio_totune"] = Variant(params.logratio_totune);
    settingsMap["logratio_tosolve"] = Variant(params.logratio_tosolve);

    return settingsMap;

}

SSolver::Parameters SSolver::Parameters::convertFromMap(const std::unordered_map<std::string, Variant> &settingsMap)
{
    Parameters params;
    params.listName = SSolver::getFromMap(settingsMap, "listName", params.listName);
    params.description = getFromMap(settingsMap, "description", params.description);

    //These are to pass the parameters to the internal star extractor

    params.apertureShape = getFromMap(settingsMap, "apertureShape", params.apertureShape);
    params.kron_fact = getFromMap(settingsMap, "kron_fact", params.kron_fact);
    params.subpix = getFromMap(settingsMap, "subpix", params.subpix);
    params.r_min = getFromMap(settingsMap, "r_min", params.r_min);
    params.magzero = getFromMap(settingsMap, "magzero", params.magzero);
    params.minarea = getFromMap(settingsMap, "minarea", params.minarea);
    params.deblend_thresh = getFromMap(settingsMap, "deblend_thresh", params.deblend_thresh);
    params.deblend_contrast = getFromMap(settingsMap, "deblend_contrast", params.deblend_contrast);
    params.clean = getFromMap(settingsMap, "clean", params.clean);
    params.clean_param = getFromMap(settingsMap, "clean_param", params.clean_param);

    params.threshold_offset = getFromMap(settingsMap, "threshold_offset", params.threshold_offset);
    params.threshold_bg_multiple = getFromMap(settingsMap, "threshold_bg_multiple", params.threshold_bg_multiple);

    //These are StellarSolver parameters used for the creation of the convolution filter
    params.fwhm = getFromMap(settingsMap, "fwhm", params.fwhm);
    params.convFilterType = getFromMap(settingsMap, "convFilterType", params.convFilterType);


    //Option to partition star extraction in separate threads or not
    params.partition = getFromMap(settingsMap, "partition", params.partition);

    //StellarSolver Star Filter Settings
    params.maxSize = getFromMap(settingsMap, "maxSize", params.maxSize);
    params.minSize = getFromMap(settingsMap, "minSize", params.minSize);
    params.maxEllipse = getFromMap(settingsMap, "maxEllipse", params.maxEllipse);
    params.initialKeep = getFromMap(settingsMap, "initialKeep", params.initialKeep);
    params.keepNum = getFromMap(settingsMap, "keepNum", params.keepNum);
    params.removeBrightest = getFromMap(settingsMap, "removeBrightest", params.removeBrightest);
    params.removeDimmest = getFromMap(settingsMap, "removeDimmest", params.removeDimmest);
    params.saturationLimit = getFromMap(settingsMap, "saturationLimit", params.saturationLimit);

    //This is a parameter specific to StellarSolver.  It determines the algorithm to use to run parallel threads for solving
    params.multiAlgorithm = getFromMap(settingsMap, "multiAlgo", params.multiAlgorithm);

    //Settings that usually get set by the Astrometry config file
    params.maxwidth = getFromMap(settingsMap, "maxwidth", params.maxwidth);
    params.minwidth = getFromMap(settingsMap, "minwidth", params.minwidth);
    params.inParallel = getFromMap(settingsMap, "inParallel", params.inParallel);
    params.solverTimeLimit = getFromMap(settingsMap, "solverTimeLimit", params.solverTimeLimit);

    //Astrometry Basic Parameters
    params.resort = getFromMap(settingsMap, "resort", params.resort);
    params.autoDownsample = getFromMap(settingsMap, "autoDownsample", params.autoDownsample);
    params.downsample = getFromMap(settingsMap, "downsample", params.downsample);
    params.search_radius = getFromMap(settingsMap, "search_radius", params.search_radius);

    //Astrometry settings that determine when to keep solutions or keep searching for better solutions
    params.logratio_tokeep = getFromMap(settingsMap, "logratio_tokeep", params.logratio_tokeep);
    params.logratio_totune = getFromMap(settingsMap, "logratio_totune", params.logratio_totune);
    params.logratio_tosolve = getFromMap(settingsMap, "logratio_tosolve", params.logratio_tosolve);


    return params;

}






