/**
 *\file MakePinApplication.cpp 
 *****************************************************************************/
#include "MakePinApplication.h"
#include "io/PinWriter.h"
#include "parameter.h"
#include "util/Params.h"
#include "io/MatchCollectionParser.h"
#include "io/SQTReader.h"
#include "util/StringUtils.h"
#include "util/MathUtil.h"
#include <sstream>
#include <iomanip>
#include <ios>
#include <map>
#include <set>
#include <tuple>

using namespace std;

const char* const MakePinApplication::NO_RETENTION_TIMES =
  "No PSM in the input has a retention time, so retention times will be "
  "unknown in the output. Comet's .txt and .pin files don't have them, but "
  "its .pep.xml file does.";

/**
 * \returns a blank PercolatorApplication object
 */
MakePinApplication::MakePinApplication() {
}

/**
 * Destructor
 */
MakePinApplication::~MakePinApplication() {}

/**
 * main method for MakePinApplication
 */
int MakePinApplication::main(int argc, char** argv) {
  vector<string> target_paths = Params::GetStrings("target input");
  vector<string> search_result_files;
  get_search_result_paths(target_paths, search_result_files);
  return main(search_result_files);
}

/**
 * \runs make-pin application
 */
int MakePinApplication::main(const vector<string>& paths) {
  //create MatchColletion 
  MatchCollectionParser parser;

  if (paths.empty()) {
    carp(CARP_FATAL, "No search paths found!");
  }

  MatchCollection* target_collection = new MatchCollection();
  MatchCollection* decoy_collection = new MatchCollection();

  int max_charge = 0;
  bool has_rtime = false;
  // Decoy matches from input files that hold no target matches, i.e. the
  // decoy files of separate target and decoy searches.
  vector<Crux::Match*> separate_decoys;
  for (vector<string>::const_iterator iter = paths.begin(); iter != paths.end(); ++iter) {
    carp(CARP_INFO, "Parsing %s", iter->c_str());
    if (StringUtils::IEndsWith(*iter, ".sqt")) {
      SQTReader::readSymbols(*iter);
    }

    MatchCollection* current_collection = parser.create(iter->c_str(), "");
    if (!target_collection->getHasDistinctMatches() && current_collection->getHasDistinctMatches()) {
      target_collection->setHasDistinctMatches(true);
      decoy_collection->setHasDistinctMatches(true);
    }
    for (int scorer_idx = (int)SP; scorer_idx < (int)NUMBER_SCORER_TYPES; scorer_idx++) {
      SCORER_TYPE_T cur_type = (SCORER_TYPE_T)scorer_idx;
      bool scored = current_collection->getScoredType(cur_type);
      target_collection->setScoredType(cur_type, scored);
      decoy_collection->setScoredType(cur_type, scored);
    }
    MatchIterator match_iter(current_collection);
    bool has_targets = false;
    vector<Crux::Match*> current_decoys;
    while (match_iter.hasNext()) {
      Crux::Match* match = match_iter.next();
      if (match->getNullPeptide()) {
        decoy_collection->addMatch(match);
        current_decoys.push_back(match);
      } else {
        target_collection->addMatch(match);
        has_targets = true;
      }
      has_rtime = has_rtime || match->getSpectrum()->hasRTime();
      int charge = match->getCharge();
      if (charge > max_charge) {
        max_charge = charge;
      }
    }
    if (!has_targets) {
      separate_decoys.insert(separate_decoys.end(), current_decoys.begin(),
                             current_decoys.end());
    }
    delete current_collection;
  }

  carp(CARP_INFO, "There are %d target matches and %d decoys",
       target_collection->getMatchTotal(), decoy_collection->getMatchTotal());
  carp(CARP_INFO, "Maximum observed charge is %d.", max_charge);

  useTargetExperimentSizeForDecoys(target_collection, separate_decoys);
  if (Params::GetInt("max-charge-feature") != 0) {
    max_charge = Params::GetInt("max-charge-feature");
    carp(CARP_INFO, "Maximum charge feature set to %d.", max_charge);
  }    
  if (target_collection->getMatchTotal() == 0) {
    carp(CARP_FATAL, "No target matches found!");
  } else if (decoy_collection->getMatchTotal() == 0) {
    carp(CARP_FATAL, "No decoy matches found!  Did you set 'decoy-prefix' properly?");
  }

  if (!has_rtime) {
    carp(CARP_WARNING, "%s", NO_RETENTION_TIMES);
  }

  //prepare output file 
  string output_filename = Params::GetString("output-file");
  if (output_filename.empty()) {
    string fileroot = Params::GetString("fileroot");
    if (!fileroot.empty()) {
      fileroot += ".";
    }
    output_filename = fileroot + "make-pin.pin";
  }
  PinWriter writer;
  writer.openFile(output_filename, Params::GetString("output-dir"),
                  Params::GetBool("overwrite"));

  for (int i = 1; i <= max_charge; i++) {
    writer.setEnabledStatus("Charge" + StringUtils::ToString(i), true);
  }
  writer.setEnabledStatus("deltCn", target_collection->getScoredType(DELTA_CN));
  writer.setEnabledStatus("deltLCn", target_collection->getScoredType(DELTA_LCN));
  bool is_sp = target_collection->getScoredType(SP);
  writer.setEnabledStatus("lnrSp", is_sp);
  writer.setEnabledStatus("Sp", is_sp);
  writer.setEnabledStatus("IonFrac", is_sp);

  bool is_refactored_xcorr = target_collection->getScoredType(TIDE_SEARCH_REFACTORED_XCORR);
  writer.setEnabledStatus("XCorr", !is_refactored_xcorr);
  writer.setEnabledStatus("RefactoredXCorr", is_refactored_xcorr);
  writer.setEnabledStatus("NegLog10PValue",
                          target_collection->getScoredType(TIDE_SEARCH_EXACT_PVAL));
  writer.setEnabledStatus("NegLog10ResEvPValue",
                          target_collection->getScoredType(RESIDUE_EVIDENCE_PVAL));
  writer.setEnabledStatus("NegLog10CombinePValue",
                          target_collection->getScoredType(BOTH_PVALUE));
  writer.setEnabledStatus("TailorScore",
                          target_collection->getScoredType(TAILOR_SCORE));
  writer.setEnabledStatus("byIonsMatched",
                          target_collection->getScoredType(BY_IONS_MATCHED));
  writer.setEnabledStatus("byIonsTotal",
                          target_collection->getScoredType(BY_IONS_TOTAL));
  writer.setEnabledStatus("byIonsFraction",
                          target_collection->getScoredType(BY_ION_FRACTION));
  writer.setEnabledStatus("byIonsRepeatMatch",
                          target_collection->getScoredType(BY_ION_REPEAT_MATCH));

  if (writer.getEnabledStatus("lnNumSP") && target_collection->getHasDistinctMatches()) {
    writer.setEnabledStatus("lnNumSP", false);
    writer.setEnabledStatus("lnNumDSP", true);
  }

  // DIAmeter related, added by Yang
  if (!MathUtil::AlmostEqual(Params::GetDouble("coeff-precursor"), 0)) {
     writer.setEnabledStatus("PrecursorIntRankM0", target_collection->getScoredType(PRECURSOR_INTENSITY_RANK_M0));
	 writer.setEnabledStatus("PrecursorIntRankM1", target_collection->getScoredType(PRECURSOR_INTENSITY_RANK_M1));
     writer.setEnabledStatus("PrecursorIntRankM2", target_collection->getScoredType(PRECURSOR_INTENSITY_RANK_M2));

  }
  if (!MathUtil::AlmostEqual(Params::GetDouble("coeff-fragment"), 0)) {
     writer.setEnabledStatus("DynFragPVal", target_collection->getScoredType(DYN_FRAGMENT_PVALUE));
     writer.setEnabledStatus("StaFragPVal", target_collection->getScoredType(STA_FRAGMENT_PVALUE));
  }
  if (!MathUtil::AlmostEqual(Params::GetDouble("coeff-rtdiff"), 0)) {
     writer.setEnabledStatus("RTDiff", target_collection->getScoredType(RT_DIFF));
  }
  if (!MathUtil::AlmostEqual(Params::GetDouble("coeff-elution"), 0)) {
     writer.setEnabledStatus("CoeluteMS1", target_collection->getScoredType(COELUTE_MS1));
     writer.setEnabledStatus("CoeluteMS2", target_collection->getScoredType(COELUTE_MS2));
     writer.setEnabledStatus("CoeluteMS1MS2", target_collection->getScoredType(COELUTE_MS1_MS2));
  }
  writer.setEnabledStatus("EnsembleScore", target_collection->getScoredType(ENSEMBLE_SCORE));

  writer.setEnabledStatus("rt", true);

  //write .pin file 
  writer.printHeader();
  writer.write(target_collection, vector<MatchCollection*>(1, decoy_collection),
               Params::GetInt("top-match"));

  delete target_collection;
  delete decoy_collection;

  return 0;
}

/**
 * Give each decoy match from a separate decoy search the lnNumSP/lnNumDSP
 * feature of its spectrum's target matches (#573). With separate target
 * and decoy searches, the decoy file reports how many decoy candidates the
 * spectrum had, which can differ from the target count (e.g. when
 * tide-index can't make a decoy for a low-complexity peptide). A feature
 * that differs by label lets Percolator learn the label, so both labels
 * use the target count. A decoy whose spectrum has no target match is an
 * error.
 *
 * Decoys from a concatenated search (an input file holding both labels)
 * are not passed here: there one count covers the spectrum's targets and
 * decoys, and a spectrum can have only decoys among its top matches.
 *
 * A spectrum is identified by its spectrum file, scan and charge. Results
 * files without a spectrum-file column report the results file itself as
 * each match's file, so target and decoy matches then never share a file
 * name. In that case the file is left out, and scan and charge identify
 * the spectrum.
 */
void MakePinApplication::useTargetExperimentSizeForDecoys(
  MatchCollection* targets,
  const vector<Crux::Match*>& decoys
) {
  if (decoys.empty()) {
    return;
  }
  typedef std::tuple<std::string, int, int> SpectrumKey;  // file, scan, z
  std::map<SpectrumKey, FLOAT_T> target_size;
  std::set<std::string> target_files;
  {
    MatchIterator iter(targets);
    while (iter.hasNext()) {
      target_files.insert(iter.next()->getFilePath());
    }
  }
  bool use_file = false;
  for (vector<Crux::Match*>::const_iterator i = decoys.begin();
       i != decoys.end() && !use_file; ++i) {
    use_file = target_files.count((*i)->getFilePath()) > 0;
  }
  {
    MatchIterator iter(targets);
    while (iter.hasNext()) {
      Crux::Match* match = iter.next();
      SpectrumKey key(use_file ? match->getFilePath() : std::string(),
                      match->getSpectrum()->getFirstScan(), match->getCharge());
      target_size[key] = match->getLnExperimentSize();
    }
  }
  for (vector<Crux::Match*>::const_iterator i = decoys.begin();
       i != decoys.end(); ++i) {
    Crux::Match* match = *i;
    SpectrumKey key(use_file ? match->getFilePath() : std::string(),
                    match->getSpectrum()->getFirstScan(), match->getCharge());
    std::map<SpectrumKey, FLOAT_T>::const_iterator found = target_size.find(key);
    if (found == target_size.end()) {
      carp(CARP_FATAL, "Decoy match for file %s, scan %d, charge %d has no "
           "target match for the same spectrum, so make-pin can't give it "
           "the target candidate count (lnNumSP/lnNumDSP). Provide the "
           "target and decoy results of the same search.",
           match->getFilePath().c_str(), std::get<1>(key), std::get<2>(key));
    }
    match->setLnExperimentSize(found->second);
  }
}

/**
 * \returns the command name for PercolatorApplication
 */
string MakePinApplication::getName() const {
  return "make-pin";
}

/**
 * \returns the description for PercolatorApplication
 */
string MakePinApplication::getDescription() const {
  return
    "[[nohtml:Given a set of search results files, generate a pin file for "
    "input to crux percolator]]"
    "[[html:<p>Make-pin is a utility program that combines a collection of "
    "target and decoy peptide-spectrum matches (PSMs) into a single file in "
    "pin format, according to <a href=\"https://github.com/percolator/"
    "percolator/wiki/Interface\">this format</a>. The resulting file can be "
    "provided as input to <code><a href=\"percolator.html\">crux percolator</a>"
    "</code>.</p><p><code>make-pin</code> requires as input two sets of PSMs, "
    "one set derived from matching observed spectra against real "
    "(&quot;target&quot;) peptides and a second set derived from matching the "
    "same spectra against &quot;decoy&quot; peptides. The output file contains, "
    "for each PSM, a set of features for use by the Percolator algorithm. These "
    "features are summarized <a href=\"../file-formats/features.html\">here</a>.</p><p>Note "
    "that, in the stand-alone version of Percolator, the functionality provided "
    "by <code>crux make-pin</code> is incorporated into a program called "
    "<code>sqt2pin</code>. However, a significant difference between <code>crux "
    "percolator</code> and the stand-alone version of the program is that "
    "<code>crux percolator</code> does not require an explicit call to "
    "<code>crux make-pin</code>: if input is provided to <code>crux percolator"
    "</code> in a non-pin format, then the input will be automatically "
    "converted to pin format.</p>]]";
}

/**
 * \returns the command arguments
 */
vector<string> MakePinApplication::getArgs() const {
  string arr[] = {
    "target input+"
  };
  return vector<string>(arr, arr + sizeof(arr) / sizeof(string));
}

/**
 * \returns the command options
 */
vector<string> MakePinApplication::getOptions() const {
  string arr[] = {
    "decoy-prefix",
    "fileroot",
    "filestem-prefixes",
    "max-charge-feature",
    "output-dir",
    "output-file",
    "overwrite",
    "parameter-file",
    "top-match",
	"unique-scannr", // added by Yang
    "verbosity"
  };
  return vector<string>(arr, arr + sizeof(arr) / sizeof(string));
}

/**
 * \returns the command outputs
 */
vector< pair<string, string> > MakePinApplication::getOutputs() const {
  vector< pair<string, string> > outputs;
  outputs.push_back(make_pair("make-pin.pin",
    "a tab-delimited file containing the input target and decoy PSMs in pin "
    "format. This file can be changed to an absolute path (see --output-file "
    "option)."));
  outputs.push_back(make_pair("make-pin.params.txt",
    "a file containing the name and value of all parameters for the current "
    "operation. Not all parameters in the file may have been used in the "
    "operation. The resulting file can be used with the --parameter-file "
    "option for other crux programs."));
  outputs.push_back(make_pair("make-pin.log.txt",
    "a log file containing a copy of all messages that were printed to "
    "standard error."));
  return outputs;
}

/**
 * \returns whether the application needs the output directory or not. (default false).
 */
bool MakePinApplication::needsOutputDirectory() const {
  return true;
}


bool MakePinApplication:: hidden() const {
  return false;
}


/*
 * Local Variables:
 * mode: c
 * c-basic-offset: 2
 * End:
 */
