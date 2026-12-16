# toy example results are stable

    {
      "type": "list",
      "attributes": {
        "names": {
          "type": "character",
          "attributes": {},
          "value": ["toyID", "decimalLongitude", "decimalLatitude", "Exclude", "Reason", "coordIssues_coordMissing_test", "coordIssues_invalidCoord_test", "coordIssues_zeroCoord_test", "coordIssues_coordConv_test", "duplicates_dupExact_test", "duplicates_dupGrid_test", "coordIssues_wrongHabitat_test", "countryStatusRange_wrongNTV_test", "countryStatusRange_wrongCTRY_test", "countryStatusRange_wrongINV_test", "countryStatusRange_score", "rangeResolver_userCountry_test", "rangeResolver_bRacatus_test", "rangeResolver_score", "centroidDetection_BIEN_test", "centroidDetection_CoordinateCleaner_test", "centroidDetection_score", "humanDetection_HumanInfluence_test", "humanDetection_UrbanAreas_test", "humanDetection_score", "institutionLocality_fromBotanicLocalityName_test", "institutionLocality_fromCoordinates_test", "institutionLocality_score", "landUse_wrongLU_test", "landUse_score", "geoOutliers_alphaHull_test", "geoOutliers_distance_test", "geoOutliers_median_test", "geoOutliers_quantileSamplingCorr_test", "geoOutliers_Grubbs_test", "geoOutliers_Dixon_test", "geoOutliers_Rosner_test", "geoOutliers_mcp_test", "geoOutliers_score", "envOutliers_missingEnv_test", "envOutliers_bxp_test", "envOutliers_Grubbs_test", "envOutliers_Dixon_test", "envOutliers_Rosner_test", "envOutliers_jack_test", "envOutliers_lof_test", "geoenvLowAccuracy_lattice_test", "geoenvLowAccuracy_percDiffCell_test", "geoenvLowAccuracy_envDiff_test", "geoenvLowAccuracy_elevDiff_test", "geoenvLowAccuracy_score", "timeAccuracy_noDate_test", "timeAccuracy_noDateFormatKnown_test", "timeAccuracy_outDateRange_test", "timeAccuracy_score"]
        },
        "row.names": {
          "type": "integer",
          "attributes": {},
          "value": [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49]
        },
        "class": {
          "type": "character",
          "attributes": {},
          "value": ["data.frame"]
        }
      },
      "value": [
        {
          "type": "double",
          "attributes": {},
          "value": [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49]
        },
        {
          "type": "double",
          "attributes": {},
          "value": [1.2703, 1.4224, 1.6265, 1.7832, 1.969, 2.183, 1.2839, 1.4282, 1.6276, 1.7662, 1.9691, 2.1685, 1.2787, 1.4227, 1.6304, 1.775, 1.9794, 2.1848, 1.2726, 1.4305, 1.6337, 1.7692, 1.978, 2.1675, 1.2703, 1.4227, 1.6153, 1.7726, 1.9824, 2.1718, "NA", 200, 0, 1.2703, 1.44, 3.5, 2.275, 1.5, 1.705, 1.525, 1.345, 2.06, 1.52, 1.88, 2.06, 1.345, 1.885, 1.715, 1.55]
        },
        {
          "type": "double",
          "attributes": {},
          "value": [41.6246, 41.627, 41.6249, 41.6187, 41.6315, 41.6284, 41.7809, 41.7672, 41.7795, 41.7732, 41.7814, 41.7779, 41.8807, 41.8761, 41.8756, 41.8808, 41.8655, 41.8745, 42.0296, 42.0289, 42.0246, 42.0322, 42.0238, 42.0199, 42.1164, 42.117, 42.1213, 42.1254, 42.1282, 42.1231, "NA", 41.9, 0, 41.6246, 41.61, 40.5, 41.475, 43.8, 41.835, 41.965, 41.71, 41.71, 41.72, 41.72, 41.96, 42.09, 42.085, 42.09, 42.55]
        },
        {
          "type": "double",
          "attributes": {},
          "value": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
        },
        {
          "type": "character",
          "attributes": {},
          "value": [null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, "No coordinates", "No valid coords", "LonLat 0 0", "Exact Duplicated coordinates", "Duplicated--GridCell", "not terrestrial habitat", null, null, null, null, null, null, null, null, null, null, null, null, null]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, true, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, true, false, false, false, false, false, false, false, false, false, false, true]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, true, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, null, null, null, null, null, null, true, false, true, true, true, true, true, true, true, true, true, true, true]
        },
        {
          "type": "double",
          "attributes": {},
          "value": [0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, "NA", "NA", "NA", "NA", "NA", "NA", 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.6667, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.3333, 0.6667]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, true, false, false, false, false, false, false, false, false, false, false, null]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null]
        },
        {
          "type": "double",
          "attributes": {},
          "value": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, "NA", "NA", "NA", "NA", "NA", "NA", 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, "NA"]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, false, false, false, false, false, false, true]
        },
        {
          "type": "double",
          "attributes": {},
          "value": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, "NA", "NA", "NA", "NA", "NA", "NA", 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, true, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null]
        },
        {
          "type": "double",
          "attributes": {},
          "value": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, "NA", "NA", "NA", "NA", "NA", "NA", 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, true, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "double",
          "attributes": {},
          "value": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, "NA", "NA", "NA", "NA", "NA", "NA", 0, 0, 0, 0, 0.5, 0, 0, 0, 0, 0, 0, 0, 0]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, false, false, false, false, true, false, false]
        },
        {
          "type": "double",
          "attributes": {},
          "value": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, "NA", "NA", "NA", "NA", "NA", "NA", 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, true, true, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, true, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null, null]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, true, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [true, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, true, true, false, false, false, false, false, false, false, false, false, false, true]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, true, true, false, false, false, false, false, false, false, false, false, false, true]
        },
        {
          "type": "double",
          "attributes": {},
          "value": [0.1429, 0, 0, 0, 0, 0.1429, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, "NA", "NA", "NA", "NA", "NA", "NA", 0.4286, 0.7143, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.2857]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, true, true, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, true, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, true, false, false, false, false, false, true, false, false, false, false, false, true, null, null, null, null, null, null, true, false, true, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, true, false, true, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, true, false, false, false, false, false, false, false, false, false, true, true]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, false, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, false, false, false, true, false, false, false]
        },
        {
          "type": "double",
          "attributes": {},
          "value": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, "NA", "NA", "NA", "NA", "NA", "NA", 0, 0.25, 0, 0, 0, 0, 0, 0, 0, 0.25, 0, 0.25, 0.25]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, true, false, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, null, true, false, false, false, false, false]
        },
        {
          "type": "logical",
          "attributes": {},
          "value": [false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, null, null, null, null, null, null, false, false, false, false, false, false, null, null, true, false, false, false, false]
        },
        {
          "type": "double",
          "attributes": {},
          "value": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, "NA", "NA", "NA", "NA", "NA", "NA", 0, 0, 0, 0, 0, 0, 1, 0.5, 0.3333, 0, 0, 0, 0]
        }
      ]
    }

