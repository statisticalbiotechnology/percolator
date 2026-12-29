#ifndef COMPOSITIONSORTER_H_
#define COMPOSITIONSORTER_H_

#include <iostream>
#include <map>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

class ScoreHolder;
class Scores;

class CompositionSorter {
 public:
  // int addPSMs(Scores& psms, bool useTDC=true);
  int addPSMs(const Scores& psms, bool useTDC = false);
  // the residues and modifications of a peptide with their counts, e.g.
  // "A2C1K1[+57.02]1": in the order of their strings, each followed by
  // its count
  std::string generateCompositionSignature(std::string_view peptide);
  int sortScorePerPeptide();
  int inCompositionCompetition(Scores& bestScoreHolders,
                               unsigned int decoysPerTarget = 1);
  int psmAndPeptide(const Scores& scores,
                    Scores& winnerPeptides,
                    unsigned int decoysPerTarget = 1);
  static void psmsOnly(const Scores& scores, Scores& winnerPeptides);
  static void retainRepresentatives(const Scores& psms,
                                    Scores& winnerPeptides,
                                    double selectionFDR,
                                    unsigned int decoysPerTarget,
                                    bool useCompositionMatch);

 protected:
  // composition signature -> number, in the order in which the signatures
  // first appear. The compositions are processed in the order of their
  // numbers; the map is only used for lookups, so its hash function and
  // iteration order do not affect the result.
  std::unordered_map<std::string, unsigned int> compositionIndex_;
  // the PSMs added, with the number of their composition and their peptide,
  // which views the PSM's own sequence; sortScorePerPeptide orders them by
  // composition, peptide and decreasing score
  struct CompositionPsm {
    unsigned int composition;
    std::string_view peptide;
    std::size_t order;  // position in which the PSM was added
    ScoreHolder* psm;
  };
  std::vector<CompositionPsm> compositionPsms_;
};

/*
 * The split of the decoys of the RESET algorithm (Algorithm S3 of the
 * percolator-RESET supplementary material): each decoy peptide is used for
 * the training with probability decoyFractionTraining, and otherwise held
 * out to estimate the FDR.
 *
 * Whatever is chosen from the data before the FDR is estimated may see the
 * held-out decoys only as targets. The split is therefore drawn before the
 * initial direction is chosen, for all PSMs of a decoy peptide at once. The
 * peptide selection, in which targets compete with decoys, needs the true
 * labels, so the held-out decoys are hidden for the choice of the direction,
 * revealed for the peptide selection and hidden again for the training.
 */
class DecoySplit {
 public:
  // Draws one random number per decoy peptide, in the order of the peptide
  // strings, so that the split does not depend on the order of the PSMs.
  // The peptides are viewed: the PSMs have to outlive the split.
  DecoySplit(const Scores& psms, double decoyFractionTraining);

  // Labels the decoys that are held out as pseudo targets. psms keeps the
  // numbers of targets and decoys, and their ratio, of the true labels.
  void hide(Scores& psms) const;
  // labels the pseudo targets as decoys again
  static void reveal(Scores& psms);

 private:
  std::unordered_set<std::string_view> heldOut_;
};

#endif /*COMPOSITIONSORTER_H_*/
