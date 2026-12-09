#include <iostream>
#include <map>
#include <vector>
#include <tuple>
// Dependencies
#include <xtensor/io/xio.hpp>
#include <xtensor/views/xview.hpp>
// PETSIRD
#include "petsird_helpers.h"
#include "petsird_helpers/geometry.h"
#include "petsird/types.h"
#include "petsird/binary/protocols.h"
//#include "petsird/hdf5/protocols.h"

// Short-hand
using namespace std;
// add flag for hdf5?
using petsird::binary::PETSIRDReader;

// Type
using det_bin_wo_ener = uint32_t;

#define Cout(MESSAGE)                \
  do                                 \
  {                                  \
    std::cout << MESSAGE;            \
    if (logfile) logfile << MESSAGE; \
  } while(0)
#define Cerr(MESSAGE)                \
  do                                 \
  {                                  \
    std::cerr << MESSAGE;            \
    if (logfile) logfile << MESSAGE; \
  } while(0)
#define Exit(CODE)                \
  do                              \
  {                               \
    if (logfile) logfile.close(); \
    exit(CODE);                   \
  } while(0)

// ===============================================================
// Function: compute_centroid_BoxShape()
// Arguments: BoxShape
// Return: Coordinate
// Description: The centroid of the 8 corners of the supplied box
//              shape is computed and returned as a coordinate.
// ===============================================================
// ===============================================================
petsird::Coordinate compute_centroid_BoxShape(const petsird::BoxShape& box_shape)
{
    // The centroid coordinate
    petsird::Coordinate centroid_coord;
    // Loop on the coordinates
    for (int i = 0; i < 3; i++)
    {
        // Reset coordinate
        centroid_coord.c[i] = 0.;
        // Loop on the 8 box corners
        for (int c = 0; c < 8; c++)
        {
            // Add corner contribution
            centroid_coord.c[i] += (box_shape.corners[c]).c[i];
        }
        // Average
        centroid_coord.c[i] /= 8.;
    }
    // Return centroid
    return centroid_coord;
}
// ===============================================================
// Function: compute_minimum_corners_distance()
// Arguments: BoxShape
// Return: float
// Description: The minimum distance between 2 corners of the 8
//              corners of the supplied box shape is computed and
//              returned as a coordinate.
// ===============================================================
// ===============================================================
float compute_minimum_corners_distance(const petsird::BoxShape& box)
{
  float result = -1.;
  // Loop on first corner
  for (int c1=0; c1<8; c1++)
  {
    // Loop on second corner
    for (int c2=c1+1; c2<8; c2++)
    {
      // Compute distance between the two corners
      float distance = 0.;
      for (int i=0; i<3; i++) distance += pow( box.corners[c1].c[i]-box.corners[c2].c[i] , 2. );
      distance = sqrt(distance);
      // Check if minimum or first distance
      if (result<0. || distance<result) result = distance;
    }
  }
  // Return the distance
  return result;
}

// ===============================================================
// ===============================================================
// Function: show_help()
// Description: Prints out help about usage and option on screen.
// ===============================================================
// ===============================================================
void show_help()
{
  cout << endl;
  cout << "Usage:  petsird_castor_converter  -in input_file.petsird  [-out path_fout]  [options]" << endl;
  cout << endl;
  cout << "[Description]:" << endl;
  cout << "  This program can be used to convert a PETSIRD file into files suitable for CASToR." << endl;
  cout << "  From the PETSIRD file, the program can output a CASToR scanner LUT description that" << endl;
  cout << "  follows the scanner description embedded into the PETSIRD file, a CASToR normalization" << endl;
  cout << "  datafile describing the set of all detector pairs in coincidence with their respective" << endl;
  cout << "  efficiencies, and a CASToR listmode datafile containing all prompt events from the" << endl;
  cout << "  PETSIRD file. By default, the program goes through all components of the PETSIRD file" << endl;
  cout << "  but writes nothing. Flags must be used to enable writing of the different output." << endl;
  cout << "  Verbose level can be upped to print detailed information about the content." << endl;
  cout << endl;
  cout << "[Options]:" << endl;
  cout << "  -in file.petsird     : Provide the input petsird file to be converter" << endl;
  cout << "  -out output          : Provide an output base name used as a prefix for all output files" << endl;
  cout << "                         (needed with option -write)." << endl;
  cout << "  -frm list            : Give the framing details for the reconstruction where 'list' is a list of frame start times, separated with commas. " << endl;
  cout << "                         Duration for each frame can also be specified using a colon after the frame start time. "<< endl;
  cout << "                         When no duration is specified for a frame, the duration will be set equal to the difference between the start of this frame and the next one."<< endl;
  cout << "                         It is mandatory to specify the duration of the last frame. For example '-frm start1:duration1,start2,start3:duration3'."<< endl;
  cout << "                         Add 's' or 'm' to specify if values are seconds or minutes (seconds is the default if none provided).  " << endl;
  cout << "                         Maximum precision of frames is milliseconds. (default: 1 frame of the whole input file duration)." << endl;
  cout << endl;
  cout << "  -scanner name        : Force the name of the scanner to be written." << endl;
  cout << "  -wscan               : Write a CASToR scanner LUT file." << endl;
  cout << "  -wnorm               : Write a CASToR normalization file." << endl;
  cout << "  -wlist               : Write a CASToR listmode datafile." << endl;
  cout << "  -delay               : Include a random estimation based on smoothed delay (Panin, Chen & Michel, IEEE MIC 2007)." << endl;
  cout << "  -vb level            : Give an integer verbose level; 0 nothing, 1 global, 2 more details," << endl;
  cout << "                         3 printing in loops, 4 even more printing, 5 become interactive (default: 1)." << endl;
  cout << "  -h, --help           : Prints this help." << endl;
  cout << endl;
}
// ======================================================================================================================
// ======================================================================================================================
// ======================================================================================================================
// M A I N   P R O G R A M
// ======================================================================================================================
// ======================================================================================================================
// ======================================================================================================================
int main(int argc, char** argv)
{
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------

  // Show help if no argument
  if (argc==1)
  {
    show_help();
    return 0;
  }

  // ----------------------------------
  // Lists of parameters
  // ----------------------------------

  // Verbose level (default is 1)
  int verbose = 1;
  // Input petsird file
  string petsird_file = "";
  // Output base name
  string path_fout = "";
  // Flag to write CASToR normalization datafile
  bool write_norm = false;
  // Flag to write CASToR listmode datafile
  bool write_list = false;
  // Flag to write CASToR scanner LUT file
  bool write_scan = false;
  // Scanner name
  string scanner_name = "";
  // Where to save the scanner hscan/lut files
  string config_path = "";
  // Flag to go into delays data
  bool flag_delay = false;

  // ----------------------------------
  // Read parameters list
  // ----------------------------------

  for (int i=1; i<argc; i++)
  {
    // Get option
    string option = (string)argv[i];
    // Input PETSIRD file
    if (option=="-in")
    {
      if (i==argc-1)
      {
        cerr << "***** Argument missing after option '" << option << "' !" << endl;
        exit(1);
      }
      petsird_file = (string)argv[i+1];
      i++;
    }
    // Output base name
    else if (option=="-out")
    {
      if (i==argc-1)
      {
        cerr << "***** Argument missing after option '" << option << "' !" << endl;
        exit(1);
      }
      path_fout = (string)argv[i+1];
      i++;
    }
    // Flags to enable actions
    else if (option=="-wnorm") write_norm = true;
    else if (option=="-wlist") write_list = true;
    else if (option=="-wscan") write_scan = true;
    else if (option=="-delay") flag_delay = true;
    // User-provided scanner name
    else if (option=="-scanner")
    {
      if (i==argc-1)
      {
        cerr << "***** Argument missing after option '" << option << "' !" << endl;
        exit(1);
      }
      scanner_name = (string)argv[i+1];
      i++;
    }
    // Where to save the scanner lut/hscan files
    else if (option=="-config")
    {
      if (i==argc-1)
      {
        cerr << "***** Argument missing after option '" << option << "' !" << endl;
        exit(1);
      }
      config_path = (string)argv[i+1];
      i++;
    }
    // Verbose level
    else if (option=="-vb")
    {
      if (i==argc-1)
      {
        cerr << "***** Argument missing after option '" << option << "' !" << endl;
        exit(1);
      }
      verbose = atoi(argv[i+1]);
      i++;
    }
    // Show help
    else if (option=="-h" || option=="--help" || option=="--h" || option=="-help")
    {
      show_help();
      return 0;
    }
    // Unknown option
    else
    {
      cerr << "***** Unknown option '" << option << "' !" << endl;
      cerr << "      Please see help using -h option." << endl;
      exit(1);
    }
  }

  // ----------------------------------
  // Checks about options
  // ----------------------------------

  // Required input PETSIRD file
  if (petsird_file=="")
  {
    cerr << "***** An input PETSIRD file is required !" << endl;
    exit(1);
  }
  // Required output base name
  if (path_fout=="")
  {
    cerr << "***** An output base name is required !" << endl;
    exit(1);
  }
  // Verbose level
  if (verbose<0)
  {
    cerr << "***** Positive verbose level required !" << endl;
    exit(1);
  }

  // ----------------------------------
  // Create log file
  // ----------------------------------

  string logfile_name = path_fout + ".log";
  ofstream logfile(logfile_name.c_str());
  if (!logfile)
  {
    cerr << "***** Failed to create output log file '" << logfile_name << "' !" << endl;
    exit(1);
  }
  // Log command line
  logfile << "==========" << endl;
  logfile << "Command line used:" << endl;
  for (int i=0; i<argc; i++) logfile << argv[i] << " ";
  logfile << endl;
  logfile << "==========" << endl;

  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------

  // Verbose
  if (verbose>1) Cout("====================================================" << endl);
  if (verbose>0) Cout("==  Initializing PETSIRD file" << endl);
  if (verbose>1) Cout("====================================================" << endl);
  if (verbose>1) Cout("--> Input PETSIRD file: " << petsird_file << endl);
  // Open the file
  PETSIRDReader reader(petsird_file.c_str());
  // Read header
  petsird::Header header;
  reader.ReadHeader(header);
  // Scanner name
  if (scanner_name=="")
  {
    // If user did not provide a scanner name, get the one in the petsird file
    scanner_name = header.scanner.model_name;
    // If scanner name is empty, then use the output base name
    if (scanner_name=="")
    {
      Cerr("!!!!! Empty scanner name ! Use output base name." << endl);
      scanner_name = path_fout.substr(path_fout.find_last_of("/\\") + 1);
    }
  }
  if (verbose>1) Cout("--> Scanner model: " << scanner_name << endl);
  // Calibration factor
  double calibration_factor = header.scanner.detection_efficiencies.calibration_factor;
  if (verbose>1) Cout("--> Calibration factor: " << calibration_factor << endl);
  // We do not want the calibration factor to be included in the efficiency factors
  bool calibration_factor_not_included = false;

  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------

  // Action
  if (verbose>1) Cout("====================================================" << endl);
  if (verbose>0) Cout("==  Going through scanner description" << endl);
  if (verbose>1) Cout("====================================================" << endl);

  // CASToR LUT scanner file
  uint32_t nb_data_written_in_lut = 0;
  FILE* flut = NULL;
  if (write_scan)
  {
    string scanner_lut_file = config_path + scanner_name + ".lut";
    flut = fopen(scanner_lut_file.c_str(), "wb");
    if (flut==NULL)
    {
      Cerr("***** Failed to create output CASToR LUT file '" << scanner_lut_file << "' !" << endl);
      Exit(1);
    }
  }

  // Declare the maps to get from petsird 2 IDs to CASToR flatenned ID
  map<tuple<petsird::TypeOfModule, det_bin_wo_ener>, uint32_t> map_petsird2castor_id;
  map<uint32_t, tuple<petsird::TypeOfModule, det_bin_wo_ener>> map_castor2petsird_id;

  // The table to get castor ids from petsird ids
  int nb_detectors_in_scanner = 0;
  for (petsird::TypeOfModule mod_type=0; mod_type<header.scanner.scanner_geometry.NumberOfReplicatedModules(); mod_type++)
  {
    nb_detectors_in_scanner += petsird_helpers::get_num_det_els(header.scanner, mod_type);

    if (header.scanner.event_energy_bin_edges[0].NumberOfBins() != 1)
    {
      Cerr("***** Currently, CASToR converter does not support scanner with mutiple energy bins!" << endl);
      Exit(1);
    }
    if (mod_type == 1)
    {
      Cerr("***** Currently, CASToR converter does not support scanner with more than one module type!" << endl);
      Exit(1);
    }
  }
  if (verbose>1) Cout("--> Number of detector in scanner : " << nb_detectors_in_scanner << endl);

  // We will search for the minimum and maximum positions in each axis independently
  // We initialize the values with the centroid position of the first detecting element
  const petsird::TypeOfModule type_of_module_zero{ 0 };
  const petsird::DetectionBin detection_bin_zero{ 0 };
  auto coord_init = compute_centroid_BoxShape(petsird_helpers::geometry::get_detecting_box(header.scanner, type_of_module_zero, detection_bin_zero));
  float min_x = coord_init.c[0];
  float min_y = coord_init.c[1];
  float min_z = coord_init.c[2];
  float max_x = coord_init.c[0];
  float max_y = coord_init.c[1];
  float max_z = coord_init.c[2];
  // We will compute the center of mass of the scanner
  double center_x = 0.;
  double center_y = 0.;
  double center_z = 0.;
  // We search for the minimum crystal dimension (to estimate the voxel size)
  float min_crys_dimension = -1.;

  // Loop over the lists of replicates module (top level in the scanner geomety)
  if (verbose>1) Cout("--> Processing scanner elements" << endl);
  uint32_t flat_index = 0;
  petsird::ExpandedDetectionBin expanded_detection_bin;
  // Unsure if init of energy index is needed
  expanded_detection_bin.energy_index = 0;
  for (petsird::TypeOfModule mod_type=0; mod_type<header.scanner.scanner_geometry.NumberOfReplicatedModules(); mod_type++)
  {
    auto& rep_module = header.scanner.scanner_geometry.replicated_modules[mod_type];
    auto& det_els = rep_module.object.detecting_elements;
    for (uint32_t rep_mod=0; rep_mod<rep_module.transforms.size(); rep_mod++)
    {
      expanded_detection_bin.module_index = rep_mod;
      for (uint32_t det_el=0; det_el<det_els.transforms.size(); det_el++)
      {
        expanded_detection_bin.element_index = det_el;
        auto box = petsird_helpers::geometry::get_detecting_box(header.scanner, mod_type, expanded_detection_bin);
        // Get the Average Detection Position (ADP)
        auto ADP = petsird_helpers::geometry::get_ADP(header.scanner, mod_type, expanded_detection_bin);
        // Verbose
        if (verbose>2)
        {
          cout << "          | Detector id: " << flat_index << " | PETSIRD detector ids [ " << mod_type << " ; " << rep_mod << " ; " << det_el << " ]" << endl;
          cout << "          | Average Detection Position (ADP) [" << ADP.c[0] << "; " << ADP.c[1] << "; " << ADP.c[2] << "] mm" << endl;
        }
        if (verbose>4)
        {
          cout << "          | Press enter to continue" << endl;
          getchar();
        }
        // Write ADP into the CASToR LUT file
        if (write_scan)
        {
          // This is the ADP of the detecting element
          nb_data_written_in_lut += fwrite(&(ADP.c[0]), sizeof(float), 1, flut);
          nb_data_written_in_lut += fwrite(&(ADP.c[1]), sizeof(float), 1, flut);
          nb_data_written_in_lut += fwrite(&(ADP.c[2]), sizeof(float), 1, flut);
          // The orientation vector is set to zero for now
          float zero = 0.;
          nb_data_written_in_lut += fwrite(&zero, sizeof(float), 1, flut);
          nb_data_written_in_lut += fwrite(&zero, sizeof(float), 1, flut);
          nb_data_written_in_lut += fwrite(&zero, sizeof(float), 1, flut);
        }
        // Add the indices to the map
        det_bin_wo_ener detection_bin = petsird_helpers::make_detection_bin(header.scanner, mod_type, expanded_detection_bin);
        tuple<petsird::TypeOfModule, petsird::DetectionBin> petsird_ids = tuple(mod_type, detection_bin);
        map_petsird2castor_id.insert({ petsird_ids, flat_index });
        map_castor2petsird_id.insert({ flat_index, petsird_ids });
        // Increment the flat index
        flat_index++;
        // Update min/max x,y,z
        if (ADP.c[0]<min_x) min_x = ADP.c[0];
        if (ADP.c[1]<min_y) min_y = ADP.c[1];
        if (ADP.c[2]<min_z) min_z = ADP.c[2];
        if (ADP.c[0]>max_x) max_x = ADP.c[0];
        if (ADP.c[1]>max_y) max_y = ADP.c[1];
        if (ADP.c[2]>max_z) max_z = ADP.c[2];
        // Update center of mass
        center_x += ((double)(ADP.c[0]));
        center_y += ((double)(ADP.c[1]));
        center_z += ((double)(ADP.c[2]));
        // Compute minimum distance between two corners and update minimul crystal dimension
        float distance = compute_minimum_corners_distance(box);
        if (min_crys_dimension<0. || distance<min_crys_dimension) min_crys_dimension = distance;
      }
    }
  }

  // Finish center of mass computation
  center_x /= ((double)flat_index);
  center_y /= ((double)flat_index);
  center_z /= ((double)flat_index);

  // Number of crystals
  uint32_t nb_crystals = flat_index;

  // Verbose
  if (verbose>1)
  {
    Cout("--> Number of detecting elements: " << flat_index << endl);
    Cout("--> Min/Max of detector elements ADP coordinates" << endl);
    Cout("  | Along X axis [ " << min_x << " ; " << max_x << " ] mm" << endl);
    Cout("  | Along Y axis [ " << min_y << " ; " << max_y << " ] mm" << endl);
    Cout("  | Along Z axis [ " << min_z << " ; " << max_z << " ] mm" << endl);
    Cout("--> Scanner center of mass: [ " << center_x << " ; " << center_y << " ; " << center_z << " ] mm" << endl);
    Cout("--> Minimum crystal dimension: " << min_crys_dimension << " mm" << endl);
  }

  // Close scanner LUT file
  if (write_scan)
  {
    fclose(flut);
    // Check for accurate writing
    if (nb_data_written_in_lut != flat_index * 6)
    {
        Cerr("***** Failed to write all data in scanner LUT file !" << endl);
        return 1;
    }
    // Verbose
    if (verbose>1) Cout("--> CASToR scanner LUT file '" << scanner_name << ".lut' written" << endl);
  }
  // Write scanner header
  if (write_scan)
  {
    string scanner_hscan_file = config_path + scanner_name + ".hscan";
    ofstream hscan(scanner_hscan_file.c_str());
    if (!hscan)
    {
      Cerr("***** Failed to open scanner header file '" << scanner_hscan_file << "' for writing !" << endl);
      Exit(1);
    }
    hscan << "modality: PET" << endl;
    hscan << "number of elements: " << flat_index << endl;
    hscan << "scanner radius: " << max(max_y-min_y, max_x-min_x) << endl;
    // Field of view dimensions
    float fov_trans_mm = min(max_y-min_y, max_x-min_x);
    float fov_axial_mm = max_z-min_z;
    hscan << "field of view transaxial: " << fov_trans_mm << endl;
    hscan << "field of view axial: " << fov_axial_mm << endl;
    // Default numbers of voxels
    float voxel_size = min_crys_dimension / 2.;
    hscan << "voxels number transaxial: " << ((int)(fov_trans_mm / voxel_size)) << endl;
    hscan << "voxels number axial: " << ((int)(fov_axial_mm / voxel_size)) << endl;
    hscan << "#################################################################" << endl;
    hscan << "# Average detection position (ADP = mean depth of interaction)  #" << endl;
    hscan << "# is already included into crystal coordinates in the LUT file. #" << endl;
    hscan << "# The coordinates in the LUT file are supposed to correspond to #" << endl;
    hscan << "# the centroid of the crystal. As it now corresponds to the ADP #" << endl;
    hscan << "# the mean depth of interaction below is set to -1, which means #" << endl;
    hscan << "# that the given coordinates are actually used for the LORs end #" << endl;
    hscan << "# points in the CASToR projectors.                              #" << endl;
    hscan << "#################################################################" << endl;
    hscan << "mean depth of interaction: -1" << endl;
    hscan << "########################################################" << endl;
    hscan << "# The following lines are irrelevant because cannot be #" << endl;
    hscan << "# known from the petsird file but required by castor.  #" << endl;
    hscan << "########################################################" << endl;
    hscan << "crystals size depth: 0." << endl;
    hscan << "number of rings in scanner: 1" << endl;
    hscan << "number of layers: 1" << endl;
    hscan << "number of crystals in layer: " << flat_index << endl;
    hscan.close();

    // Verbose
    if (verbose>1) Cout("--> CASToR scanner header file '" << scanner_hscan_file << "' written" << endl);
  }

  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------

  // Crystal map that will contain the number of crystals with which each crystal can be in coincidence
  uint32_t* fansum_pairs  = (uint32_t*)malloc(nb_crystals*sizeof(uint32_t));

  // Verbose
  if (verbose>1) Cout("====================================================" << endl);
  if (verbose>0) Cout("==  Going through normalization components" << endl);
  if (verbose>1) Cout("====================================================" << endl);
  // Initialize fansum_pairs to 0 (they will be counted based on efficiency factors)
  for (uint32_t c=0; c<nb_crystals; c++) fansum_pairs[c] = 0;
  // Open castor normalization file
  string castor_norm_file = path_fout + "_norm.cdf";
  FILE* fnorm = NULL;
  if (write_norm)
  {
    fnorm = fopen(castor_norm_file.c_str(), "wb");
    if (fnorm==NULL)
    {
      Cerr("***** Failed to create output CASToR normalization file '" << castor_norm_file << "' !" << endl);
      Exit(1);
    }
  }
  uint64_t nb_data_written_in_norm = 0;
  uint64_t nb_valid_lors = 0;
  uint64_t size_of_a_norm_lor = 3;

  // Start a double loop over the detector elements with duplicates
  if (verbose>1) Cout("--> Loop over all possible detector elements pairs" << endl);
  for (uint32_t id1=0; id1<flat_index; id1++)
  {
    for (uint32_t id2=id1+1; id2<flat_index; id2++)
    {
      // Get the detection efficiency for this detector pair (TODO: manage energies)
      const petsird::TypeOfModulePair type_of_module_pair{ 0, 0 }; // TODO manage different module pairs
      // Note that the get_detection_efficiency function assumes first index to be greater than second one due to triangular matrix encoding
      float eff = petsird_helpers::get_detection_efficiency( header.scanner, type_of_module_pair, id2, id1, calibration_factor_not_included );
      // Verbose
      if (verbose>2) cout << "  --> Pair [ " << id1 << " ; " << id2 << " ] efficiency is " << eff << endl << flush;
      if (verbose>4)
      {
        cout << "    | Press enter to continue" << endl;
        getchar();
      }
      // Consider the LOR valid only if efficiency is strictly positive
      if (eff>0.)
      {
        // Compute normalization factor as the inverse of efficiency
        float norm = 1. / eff;
        // Write data
        if (write_norm)
        {
          nb_data_written_in_norm += fwrite(&norm, sizeof(float), 1, fnorm);
          nb_data_written_in_norm += fwrite(&id1, sizeof(uint32_t), 1, fnorm);
          nb_data_written_in_norm += fwrite(&id2, sizeof(uint32_t), 1, fnorm);
        }
        // Increment the number of valid lors
        nb_valid_lors++;
        // Increment the number of fansum pairs
        fansum_pairs[id1]++;
        fansum_pairs[id2]++;
      }
    }
  }

  // Verbose
  if (verbose>1) Cout("--> Number of valid LORs: " << nb_valid_lors << endl);

  // Close CASToR norm file
  if (write_norm)
  {
    fclose(fnorm);
    if (nb_data_written_in_norm!=nb_valid_lors*size_of_a_norm_lor)
    {
      Cerr("***** Failed to write all data into CASToR normalization file !" << endl);
      Exit(1);
    }
    if (verbose>1) Cout("--> CASToR normalization file '" << castor_norm_file << "' written" << endl);
  }

  // Write castor header file
  if (write_norm)
  {
    string castor_hnorm_file = path_fout + "_norm.cdh";
    ofstream cdhn(castor_hnorm_file.c_str());
    if (!cdhn)
    {
      Cerr("***** Failed to create castor normalization header file '" << castor_hnorm_file << "' for writing !" << endl);
      Exit(1);
    }
    cdhn << "Scanner name: " << scanner_name << endl;
    cdhn << "Data filename: " << castor_norm_file.substr(castor_norm_file.find_last_of("/\\") + 1) << endl;
    cdhn << "Number of events: " << nb_valid_lors << endl;
    cdhn << "Data mode: normalization" << endl;
    cdhn << "Data type: PET" << endl;
    cdhn << "Start time (s): 0" << endl;
    cdhn << "Duration (s): 1" << endl; // bnm Change to support time packets
    cdhn << "Normalization correction flag: 1" << endl;
    cdhn.close();
    // Verbose
    if (verbose>1) Cout("--> CASToR normalization header file '" << castor_hnorm_file << "' written" << endl);
  }

  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------

  // Create a crystal map to count a fansum of delays
  double* fansum_delays = (double*)malloc(nb_crystals*sizeof(double));
  for (uint32_t c=0; c<nb_crystals; c++) fansum_delays[c] = 0.;

  // Boolean saying if there are delayed events included in the PETSIRD file
  bool delayed_included = false;

  // Flag for going through listmode delay data
  if (flag_delay)
  {
    // Verbose
    if (verbose>1) Cout("====================================================" << endl);
    if (verbose>0) Cout("==  Processing PETSIRD delayed events" << endl);
    if (verbose>1) Cout("====================================================" << endl);

    // ---------------------------
    // Processing events
    // ---------------------------

    // Process events by time blocks
    float lastest_time = numeric_limits<float>::min();
    float earliest_time = numeric_limits<float>::max();
    uint32_t event_time = 0.F;
    petsird::TimeBlock time_block;
    uint32_t time_block_index = 0;

    uint64_t nb_delays = 0;
    bool is_time_monotone = true;

    // Loop on time blocks
    if (verbose>1) Cout("--> Processing time blocks" << endl);
    while (reader.ReadTimeBlocks(time_block))
    {
      // Check if it is an actual event time block
      if (std::holds_alternative<petsird::EventTimeBlock>(time_block))
      {
        // ----- T I M E   M A N A G E M E N T
        auto& event_time_block = std::get<petsird::EventTimeBlock>(time_block);
        if ((is_time_monotone == true) && (event_time_block.time_interval.stop < event_time))
        {
          is_time_monotone = false;
          lastest_time += 1;
          // CASToR stop processing the event after the time interval is reached. It is a
          // problem when a file is the concatenation of multiple acquisitions with same
          // time interval
          if (verbose>1) Cerr("!!!!! Time is not monotone. Last time observed is increased by 1ms" << endl);
        }
        // bnm start or end?
        event_time = event_time_block.time_interval.stop;

        if (event_time > lastest_time)
        {
          lastest_time = event_time;
          if (is_time_monotone == false)
          {
            // Since one could concatenate two acquisitions with the second having a longer
            // duration, we need to re-check, if needed, if time is monotone each time the
            // largest time is registered.
            is_time_monotone = true;
          }
        }
        if (event_time_block.time_interval.start < earliest_time) earliest_time = event_time_block.time_interval.start;
        if (verbose>2) cout << "  --> Time block index " << time_block_index << " with time " << event_time << " and last time observed " << lastest_time << endl << flush;
        // ----- D E L A Y E D   M A N A G E M E N T
        const petsird::TypeOfModulePair type_of_module_pair{ 0, 0 };
        if (event_time_block.delayed_events.size()==0)
        {
          if (verbose>2) cout << "    | No delayed event" << endl << flush;
	        // Break the loop if no delayed seen up to the 100th time block
          if (!delayed_included && time_block_index==100) break;
        }
        else
        {
          // Delayed events found; update the flag
          delayed_included = true;
          // Verbose
          if (verbose>2) cout << "    | Number of delayed events: " << event_time_block.delayed_events[type_of_module_pair[0]][type_of_module_pair[1]].size() << endl << flush;
          if (verbose>5)
          {
            cout << "    | Press enter to continue" << endl;
            getchar();
          }
          // Note: just doing one module-type ATM
          for (auto& event : event_time_block.delayed_events[type_of_module_pair[0]][type_of_module_pair[1]])
          {
            // Verbose
            if (verbose>3) cout << "--> Process new event #" << nb_delays << endl;
            if (verbose>3) cout << "  | Time: " << event_time << endl;
            // Normalization factor (inverse of efficiency)
            //float norm = 1.;
            //float eff = petsird_helpers::get_detection_efficiency( header.scanner, type_of_module_pair, event.detection_bins[0], event.detection_bins[1], calibration_factor_not_included );
            //if (eff>0.) norm = 1. / eff;
            //if (verbose>=4) cout << "  | normalization factor: " << norm << endl;
            // Make petsird tuple indices
            tuple<petsird::TypeOfModule, petsird::DetectionBin> petsird_id1 = tuple(0, event.detection_bins[0]);
            tuple<petsird::TypeOfModule, petsird::DetectionBin> petsird_id2 = tuple(0, event.detection_bins[1]);
            // Get corresponding castor indices into the map
            auto search1 = map_petsird2castor_id.find(petsird_id1);
            auto search2 = map_petsird2castor_id.find(petsird_id2);
            uint32_t castor_id1 = search1->second;
            uint32_t castor_id2 = search2->second;
            // Add this delay event in the fansum (we correct here for efficiency to get a corrected fan sum)
            //fansum_delays[castor_id1] += ((double)norm);
            //fansum_delays[castor_id2] += ((double)norm);
            fansum_delays[castor_id1] += 1.;
            fansum_delays[castor_id2] += 1.;
            // Increment number of delays
            nb_delays++;
          }
        }
        // Increment time block index
        time_block_index++;
      }
    }
    // ---------------------------
    // Case: no delay found in file
    // ---------------------------
    if (!delayed_included)
    {
      if (verbose>0) Cout("--> No delayed events in PETSIRD datafile" << endl);
    }
    // ---------------------------
    // Continue with variance reduction
    // ---------------------------
    else
    {
      // Verbose
      if (verbose>1)
      {
        Cout("--> Number of delayed events: " << nb_delays << endl);
        Cout("--> Proceed with variance reduction based on Panin, Chen & Michel (IEEE NSS/MIC 2007)" << endl);
      }
      // -----
      // Here we follow the method from Panin, Chen and Michel in IEEE NSS/MIC 2007 proceeding.
      // -----
      // Allocate the single rates to be estimated
      double* singles_rates_current = (double*)malloc(nb_crystals*sizeof(double));
      double* singles_rates_updated = (double*)malloc(nb_crystals*sizeof(double));
      // Initialization following equation (11) of the proceeding
      for (uint32_t c=0; c<nb_crystals; c++)
      {
        if (fansum_pairs[c]==0) singles_rates_updated[c] = 0.;
        else singles_rates_updated[c] = sqrt( fansum_delays[c] / ((double)(fansum_pairs[c])) );
      }
      // Start surrogate function algorithm from equation (13)
      int nb_iterations = 10;
      for (int it=0; it<nb_iterations; it++)
      {
        //cout << "iteration " << it << endl << flush;
        // Refresh current estimate
        for (uint32_t k=0; k<nb_crystals; k++) singles_rates_current[k] = singles_rates_updated[k];
        // Update each crystal estimation
        for (uint32_t k=0; k<nb_crystals; k++)
        {
          // Compute contributions in coincidence: sum_j(w_kj * s_j)
          double coincidences = 0.;
          for (uint32_t j=0; j<nb_crystals; j++)
          {
            // Get efficiency to know w_kj
            const petsird::TypeOfModulePair type_of_module_pair{ 0, 0 };
            uint32_t id1 = k;
            uint32_t id2 = j;
            if (j>k)
            {
              id1 = j;
              id2 = k;
            }
            float eff = petsird_helpers::get_detection_efficiency( header.scanner, type_of_module_pair, id1, id2, calibration_factor_not_included );
            if (eff>0.) coincidences += singles_rates_current[j];
          }
          double term = ((double)(fansum_pairs[k])) * singles_rates_current[k] - coincidences;
          // Compute updated estimation
          singles_rates_updated[k] = (1./(2.*((double)(fansum_pairs[k]))))
                                   * ( term + sqrt( term*term + 4.*((double)(fansum_pairs[k]))*fansum_delays[k] ) );
        } 
      }


      /*
      double sum_raw_fansum = 0.;
      const petsird::TypeOfModulePair type_of_module_pair{ 0, 0 };
      for (uint32_t c1= 0; c1<flat_index; c1++) for (uint32_t c2=c1+1; c2<flat_index; c2++)
      {
        if (petsird_helpers::get_detection_efficiency( header.scanner, type_of_module_pair, c2, c1, calibration_factor_not_included ) > 0.)
          sum_raw_fansum += singles_rates_updated[c1] * singles_rates_updated[c2];
      }
      cout << "sum_raw_fansum: " << sum_raw_fansum << endl;
      */
      
      // Copy content of the estimated singles rates into the fansum_delays array that is global
      // and will be used later to fill the random estimation in the CASToR datafile
      for (uint32_t c=0; c<nb_crystals; c++) fansum_delays[c] = singles_rates_updated[c];
      // Free tables
      free(singles_rates_current);
      free(singles_rates_updated);
    }
    /*
    // ---------------------------
    // Scale the fansum so that the total deduced delays correspond to the actual number of delayed events
    // ---------------------------
    if (delayed_included)
    {
      // Verbose
      if (verbose>1)
      {
        Cout("--> Number of delayed events: " << nb_delays << endl);
        Cout("--> Finish computation of smoothed randoms estimate" << endl);
      }
      // Compute expanded fansum in LOR space affected by efficiency to be comparable to delay counts
      double sum_raw_fansum = 0.;
      const petsird::TypeOfModulePair type_of_module_pair{ 0, 0 };
      for (uint32_t c1= 0; c1<flat_index; c1++) for (uint32_t c2=c1+1; c2<flat_index; c2++)
      {
        sum_raw_fansum += fansum_delays[c1] * fansum_delays[c2]
                        * ((double)(petsird_helpers::get_detection_efficiency( header.scanner, type_of_module_pair, c2, c1, calibration_factor_not_included )));
      }
      // Compute scaling factor
      float fansum_scaling_factor = sqrt( ((float)nb_delays) / sum_raw_fansum );
      for (uint32_t c= 0; c<flat_index; c++) fansum_delays[c] *= fansum_scaling_factor;
    }
    */

  // End if going through delay data
  }

  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------
  // -------------------------------------------------------------------------------

  // Close PETSIRD file (may have been through time block with delays, and cannot rewind)
  reader.Close();
  // Open the file
  PETSIRDReader reader_prompt(petsird_file.c_str());
  // Read header
  reader_prompt.ReadHeader(header);

  // Verbose
  if (verbose>1) Cout("====================================================" << endl);
  if (verbose>0) Cout("==  Processing PETSIRD listmode data" << endl);
  if (verbose>1) Cout("====================================================" << endl);

  // ---------------------------
  // TOF management
  // ---------------------------
  bool tof_enable = false;
  double speed_of_light_in_mm_per_ps = 0.299792458;
  double tof_measurement_range_in_ps = -1.;
  double tof_resolution_in_ps = -1.;
  bool tof_quantization = true;
  double tof_quantization_bin_size_in_ps = -1.;
  // Search for the higher number of TOF bins through pairs of module types
  int max_nb_tof_bins = 1;
  bool varying_number_of_tof_bins = false;
  for (yardl::Size mod_type1=0; mod_type1<header.scanner.scanner_geometry.NumberOfReplicatedModules(); mod_type1++)
  {
    for (yardl::Size mod_type2=mod_type1; mod_type2<header.scanner.scanner_geometry.NumberOfReplicatedModules(); mod_type2++)
    {
      int curr_nb_tof_bins = header.scanner.tof_bin_edges[mod_type1][mod_type2].NumberOfBins();
      if (curr_nb_tof_bins > max_nb_tof_bins)
      {
        if (max_nb_tof_bins!=1) varying_number_of_tof_bins = true;
        max_nb_tof_bins = curr_nb_tof_bins;
      }
    }
  }

  // If more than one TOF bin, then we assume TOF is enable
  if (max_nb_tof_bins!=1)
  {
    // IMPORTANT NOTE: CASToR works in the following way wrt TOF. For histogram/sinogram,
    // the TOF bin size is unique. For listmode data, the measurement is supposed to be a
    // value which can or cannot be quantized. If quantized, then, the quantization bin
    // size can be supplied in the header of the datafile which can be taken into account
    // in the projector. For the conversion of PETSIRD to CASToR data, we will use this
    // quantization bin size as the PETSIRD bin size. Then, each event will be affected
    // by a value at the middle of the associated TOF bin. The quantization bin size is
    // supposed to be fixed in CASToR, so we check for the standard deviation of the
    // PETSIRD TOF bin sizes to decide if the hypothesis holds or not, based on a
    // threshold value that can be adjusted below. This threshold should not be zero to
    // avoid numerical rounding problems. In case the PETSIRD data use varying TOF bin
    // size, a workaround could be used by not providing the quantization bin size in
    // CASToR. That way, CASToR will assume that TOF measurements provided for each event
    // are continuous, so the projector will simply use a Gaussian function centered on
    // the measurement to model the TOF function. This is what is implemented below but
    // we still throw a warning to warn the user.
    //
    // TODO: for the moment the following code only works for module types that have the
    //       same TOF resolution and number of bins. So we crash if not the case.
    if (varying_number_of_tof_bins)
    {
      Cerr("***** Multiple TOF number of bins not supported YET !" << endl);
      return 1;
    }
    float tof_resolution_default = header.scanner.tof_resolution[0][0];
    if (header.scanner.scanner_geometry.NumberOfReplicatedModules()>1)
    {
      for (yardl::Size mod_type1=1; mod_type1<header.scanner.scanner_geometry.NumberOfReplicatedModules(); mod_type1++)
      {
        for (yardl::Size mod_type2=mod_type1; mod_type2<header.scanner.scanner_geometry.NumberOfReplicatedModules(); mod_type2++)
        {
          if (header.scanner.tof_resolution[mod_type1][mod_type2]!=tof_resolution_default)
          {
            Cerr("***** Varying TOF resolution not supported, YET !" << endl);
            return 1;
          }
        }
      }
    }
    tof_enable = true;
    // TOF resolution in ps (needed by castor)
    tof_resolution_in_ps = tof_resolution_default * 2. / speed_of_light_in_mm_per_ps;
    // Verbose
    if (verbose>1)
    {
      Cout("--> TOF FWHM resolution: " << tof_resolution_default << " mm (" << tof_resolution_in_ps << " ps)" << endl);
      Cout("--> Number of TOF bins: " << max_nb_tof_bins << endl);
      Cout("--> PETSIRD TOF bin edges: " << header.scanner.tof_bin_edges[0][0].edges << endl);
    }
    // Compute mean TOF bin size in mm from petsird header values
    double mean_tof_bin_size_in_mm = 0.;
    for (int tb=0; tb<max_nb_tof_bins; tb++)
      mean_tof_bin_size_in_mm += header.scanner.tof_bin_edges[0][0].edges[tb+1] - header.scanner.tof_bin_edges[0][0].edges[tb];
    mean_tof_bin_size_in_mm /= ((double)(max_nb_tof_bins));
    // Compute standard deviation of the TOF bin size
    double stdv_tof_bin_size_in_mm = 0.;
    for (int tb=0; tb<max_nb_tof_bins; tb++)
      stdv_tof_bin_size_in_mm += pow((mean_tof_bin_size_in_mm - header.scanner.tof_bin_edges[0][0].edges[tb+1] + header.scanner.tof_bin_edges[0][0].edges[tb]) , 2.);
    stdv_tof_bin_size_in_mm /= ((double)(max_nb_tof_bins));
    // Check hypothesis that the TOF bin size is fixed
    double difference_in_tof_bin_size_tolerance_in_percent = 0.1;
    if (100. * stdv_tof_bin_size_in_mm / mean_tof_bin_size_in_mm > difference_in_tof_bin_size_tolerance_in_percent)
    {
      // TOF bin size not fixed: see note above
      Cerr("!!!!! TOF bin size of PETSIRD data has been detected to be variable whereas CASToR currently only works with fixed bin size." << endl);
      Cerr("!!!!! The measurement of the TOF for each event will thus be assumed to be continuous and the value provided will be the one" << endl);
      Cerr("!!!!! at the center of the TOF bin. For more information, see the CASToR TOF related documentation or the technical note by" << endl);
      Cerr("!!!!! Filipovic et al, Phys Med Biol, 2019: 'Time-of-flight (TOF) implementation for PET reconstruction in practice'." << endl);
      // Measurements assumed to be continuous as opposed to quantized
      tof_quantization = false;
    }
    else
    {
      // Affect the CASToR quantization bin size as the mean TOF bin size from PETSIRD data
      tof_quantization_bin_size_in_ps = mean_tof_bin_size_in_mm * 2. / speed_of_light_in_mm_per_ps;
      // Verbose
      if (verbose>1) Cout("--> CASToR quantization bin size: " << tof_quantization_bin_size_in_ps << " ps" << endl);
    }
    // Compute the range of TOF measurements for CASToR
    tof_measurement_range_in_ps = ( header.scanner.tof_bin_edges[0][0].edges[max_nb_tof_bins] - header.scanner.tof_bin_edges[0][0].edges[0] )
                                * 2. / speed_of_light_in_mm_per_ps;
    // Verbose
    if (verbose>1) Cout("--> CASToR TOF measurement range: " << tof_measurement_range_in_ps << " ps" << endl);
  }

  // ---------------------------
  // Processing events
  // ---------------------------

  // Process events by time blocks
  std::size_t num_prompts = 0;
  float lastest_time = numeric_limits<float>::min();
  float earliest_time = numeric_limits<float>::max();
  uint32_t event_time = 0.F;
  petsird::TimeBlock time_block;
  uint32_t time_block_index = 0;

  // Open castor data file
  string castor_data_file = path_fout + ".cdf";
  FILE* fcastor = NULL;
  if (write_list)
  {
    fcastor = fopen(castor_data_file.c_str(), "wb");
    if (fcastor==NULL)
    {
      Cerr("***** Failed to create output CASToR data file '" << castor_data_file << "' !" << endl);
      Exit(1);
    }
  }
  uint64_t nb_data_written = 0;
  uint64_t nb_events = 0;
  bool is_time_monotone = true;

  // Loop on time blocks
  if (verbose>1) Cout("--> Processing time blocks" << endl);
  while (reader_prompt.ReadTimeBlocks(time_block))
  {
    // Check if it is an actual event time block
    if (std::holds_alternative<petsird::EventTimeBlock>(time_block))
    {
      // ----- T I M E   M A N A G E M E N T
      auto& event_time_block = std::get<petsird::EventTimeBlock>(time_block);
      if ((is_time_monotone == true) && (event_time_block.time_interval.stop < event_time))
      {
        is_time_monotone = false;
        lastest_time += 1;
        // CASToR stop processing the event after the time interval is reached. It is a
        // problem when a file is the concatenation of multiple acquisitions with same
        // time interval
        if (verbose>1) Cout("!!!!! Time is not monotone. Last time observed is increased by 1ms" << endl);
      }
      // bnm start or end?
      event_time = event_time_block.time_interval.stop;

      if (event_time > lastest_time)
      {
        lastest_time = event_time;
        if (is_time_monotone == false)
        {
          // Since one could concatenate two acquisitions with the second having a longer
          // duration, we need to re-check, if needed, if time is monotone each time the
          // largest time is registered.
          is_time_monotone = true;
        }
      }
      if (event_time_block.time_interval.start < earliest_time) earliest_time = event_time_block.time_interval.start;
      if (verbose>2) cout << "  --> Time block index " << time_block_index << " with time " << event_time << " and last time observed " << lastest_time << endl << flush;

      // ----- P R O M P T S   M A N A G E M E N T
      const petsird::TypeOfModulePair type_of_module_pair{ 0, 0 };
      num_prompts += event_time_block.prompt_events[type_of_module_pair[0]][type_of_module_pair[1]].size();
      if (verbose>2) cout << "    | Number of prompts: " << num_prompts << endl << flush;
      if (verbose>5)
      {
        cout << "    | Press enter to continue" << endl;
        getchar();
      }
      // Note: just doing one module-type ATM
      for (auto& event : event_time_block.prompt_events[type_of_module_pair[0]][type_of_module_pair[1]])
      {
        // Verbose
        if (verbose>=4) cout << "--> Process new event #" << nb_events << endl;

        // Write in castor file: 1 --> time
        if (write_list)
        {
          nb_data_written += fwrite(&event_time, sizeof(uint32_t), 1, fcastor);
        }
        if (verbose>=4) cout << "  | Time: " << event_time << endl;
        // Make petsird tuple indices
        tuple<petsird::TypeOfModule, petsird::DetectionBin> petsird_id1 = tuple(0, event.detection_bins[0]);
        tuple<petsird::TypeOfModule, petsird::DetectionBin> petsird_id2 = tuple(0, event.detection_bins[1]);
        // Get corresponding castor indices into the map
        auto search1 = map_petsird2castor_id.find(petsird_id1);
        auto search2 = map_petsird2castor_id.find(petsird_id2);
        uint32_t castor_id1 = search1->second;
        uint32_t castor_id2 = search2->second;
        // Get normalization factor (inverse of efficiency)
        float eff = petsird_helpers::get_detection_efficiency( header.scanner, type_of_module_pair, event.detection_bins[0], event.detection_bins[1], calibration_factor_not_included );
        float norm = 0.;
        if (eff>0.) norm = 1. / eff;
        if (verbose>3) cout << "  | normalization factor: " << norm << endl;
        // Write in castor file: 2,3 --> random and normalization correction factor
        if (write_list)
        {
          if (delayed_included)
          {
            float random_estimate = fansum_delays[castor_id1] * fansum_delays[castor_id2] * eff;
            nb_data_written += fwrite(&random_estimate, sizeof(float), 1, fcastor);
          }
          nb_data_written += fwrite(&norm, sizeof(float), 1, fcastor);
        }
        // TOF management
        if (tof_enable)
        {
          // Compute TOF measurement considered in the center of the TOF bin
          float petsird_tof_middle_point_in_mm = (header.scanner.tof_bin_edges[0][0].edges[event.tof_idx+1]+header.scanner.tof_bin_edges[0][0].edges[event.tof_idx])/2.;
          float castor_tof_measurement_in_ps = petsird_tof_middle_point_in_mm * 2. / speed_of_light_in_mm_per_ps;
          // Write in castor file: 4 --> TOF value
          if (write_list) nb_data_written += fwrite(&castor_tof_measurement_in_ps, sizeof(float), 1, fcastor);
          if (verbose>3) cout << "  | TOF measurement (ps): " << castor_tof_measurement_in_ps << endl;
        }
        // Write in castor file: 5 --> crystal indices
        if (write_list)
        {
          nb_data_written += fwrite(&castor_id1, sizeof(uint32_t), 1, fcastor);
          nb_data_written += fwrite(&castor_id2, sizeof(uint32_t), 1, fcastor);
        }
        if (verbose>3) cout << "  | ID1: " << castor_id1 << " | ID2: " << castor_id2 << endl;
        // Increment number of events
        nb_events++;
      }
      // Increment time block index
      time_block_index++;
    }
  }

  // Verbose
  if (verbose>1) Cout("--> Number of prompt events: " << nb_events << endl);

  // Close castor datafile
  if (write_list)
  {
    fclose(fcastor);
    uint64_t nb_data_per_event = 4;
    if (tof_enable) nb_data_per_event++;
    if (delayed_included) nb_data_per_event++;
    if (nb_data_written != nb_events * nb_data_per_event)
    {
      Cerr("***** Failed to write all data in castor data file !" << endl);
      Exit(1);
    }
    if (verbose>1) Cout("--> CASToR datafile '" << castor_data_file << "' written" << endl);
  }
  // Write castor header file
  if (write_list)
  {
    string castor_header_file = path_fout + ".cdh";
    ofstream cdh(castor_header_file.c_str());
    if (!cdh)
    {
      Cerr("***** Failed to create castor header file '" << castor_header_file << "' for writing !" << endl);
      Exit(1);
    }
    cdh << "## This header and data were generated by petsird2castor convert ##" << endl;
    cdh << "Scanner name: " << scanner_name << endl;
    cdh << "Data filename: " << castor_data_file.substr(castor_data_file.find_last_of("/\\") + 1) << endl;
    cdh << "Number of events: " << nb_events << endl;
    cdh << "Data mode: listmode" << endl;
    cdh << "Data type: PET" << endl;
    cdh << "Start time (s): " << earliest_time / 1000 << endl;
    cdh << "Duration (s): " << lastest_time / 1000 << endl;
    cdh << "Normalization correction flag: 1" << endl;
    if (delayed_included) cdh << "Random correction flag: 1" << endl;
    else cdh << "Normalization correction flag: 0" << endl;
    if (tof_enable)
    {
      cdh << "TOF information flag: 1" << endl;
      cdh << "TOF resolution (ps): " << tof_resolution_in_ps << endl;
      cdh << "List TOF measurement range (ps): " << tof_measurement_range_in_ps << endl;
      if (tof_quantization) cdh << "List TOF quantization bin size (ps): " << tof_quantization_bin_size_in_ps << endl;
      cdh << "Per event TOF resolution flag: 0" << endl;
    }
    else
    {
      cdh << "TOF information flag: 0" << endl;
    }
    cdh << "Calibration factor: " << calibration_factor << endl;
    cdh.close();
    // Verbose
    if (verbose>1) Cout("--> CASToR header file '" << castor_header_file << "' written" << endl);
  }

  // Close file
  reader_prompt.Close();

  // Free all mallocs
  if (fansum_pairs) free(fansum_pairs);
  if (fansum_delays) free(fansum_delays);

  // Close logfile
  if (logfile) logfile.close();

  // End
  return 0;
}
