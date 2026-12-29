import logging
from collections import Counter, defaultdict

import numpy as np

from trviz.utils import get_motifs_from_visited_states_and_region, is_valid_sequence

logger = logging.getLogger(__name__)

DP_MODULE = "DP"
try:
    from trviz.cy.decompose import decompose_cy

    DP_MODULE = "DP_CY"
except ImportError:
    logger.warning("Cython is not available. Using pure python implementation for decomposition")


class Decomposer:
    def __init__(self, mode=DP_MODULE):
        if mode == "DP_CY":
            self.mode = mode
        elif mode == "DP":
            self.mode = mode
        elif mode == "HMM":
            self.mode = mode
        else:
            raise ValueError(f"{mode} is invalid mode for tandem repeat decomposer.")

    @staticmethod
    def refine(decomposed_trs: list[list[str]], verbose=False) -> list[list[str]]:
        """
        There can be multiple optimal ways to decompose a string into motifs.
        A simple example would be an insertion of a sequence in the boundary of motifs.
        The sequence can be inserted either in the first motif or the second motif.
        The decomposition algorithm may choose either of them.
        This method refines the decomposed TRs to remove redundant motifs.

        Algorithm:
        1. For every pair of consecutive motifs, check if there is another pair of motifs such that
        the concatenation of the two motifs is the same as the concatenation of the consecutive motifs.
        2. If there is such a pair, replace the low frequency pair with the higher frequency pair.

        :param decomposed_trs: A list of decomposed TRs
        :param verbose: If True, print the debugging messages
        :return: A list of refined decomposed TRs
        """
        motif_pair_counter = Counter()
        motif_pair_str_counter = Counter()
        motif_pair_str_to_motif_pair = defaultdict(set)

        # Count motif pairs
        for tr in decomposed_trs:
            for i in range(len(tr) - 1):
                first_motif, second_motif = tr[i], tr[i + 1]
                motif_pair = (first_motif, second_motif)
                motif_pair_str = "".join(motif_pair)

                motif_pair_counter[motif_pair] += 1
                motif_pair_str_counter[motif_pair_str] += 1
                motif_pair_str_to_motif_pair[motif_pair_str].add(motif_pair)

        refined_trs = []
        for tr in decomposed_trs:
            for i in range(len(tr) - 1):
                first_motif, second_motif = tr[i], tr[i + 1]
                motif_pair = (first_motif, second_motif)

                # After replacement, a new pair can be created. In this case, we just skip
                if motif_pair_counter[motif_pair] == 0:
                    continue

                # find the most frequent pair and replace the low frequency pair with the high frequency pair
                if motif_pair_counter[motif_pair] < motif_pair_str_counter["".join(motif_pair)]:
                    max_frequency = 0
                    max_frequency_motif_pair = None
                    candidate_pairs = motif_pair_str_to_motif_pair["".join(motif_pair)]
                    for candidate_pair in candidate_pairs:
                        if motif_pair_counter[candidate_pair] > max_frequency:
                            max_frequency = motif_pair_counter[candidate_pair]
                            max_frequency_motif_pair = candidate_pair
                    if verbose:
                        logger.info("Multiple pairs found %s", candidate_pairs)
                        logger.info("Max frequency motif pair: %s", max_frequency_motif_pair)

                    tr[i], tr[i + 1] = max_frequency_motif_pair
            refined_trs.append(tr)

        return refined_trs

    def decompose(self, sequence, motifs, **kwargs):
        """
        Decompose sequence into motifs
        :param sequence: a string of tandem repeat sequence
        :param motifs: a set of motifs to be used for decomposition. Each motif should be at least 2 bp long;
                       boundaries after a 1 bp motif are not detected.
        :param kwargs: keyword arguments for decomposer. match_score, mismatch_score, insertion_score, and
                       deletion_score must be integers between -1000 and 1000. Custom scores can change where motifs
                       are split, so check the results when not using the defaults.
        :return: decomposed sequence
        """
        if not isinstance(sequence, str):
            raise TypeError("Sequence must be a string")
        if isinstance(motifs, str):
            motifs = [motifs]  # only one string is given
        if not isinstance(motifs, list):
            raise TypeError("Motifs must be a list of strings")

        sequence = sequence.upper()
        motifs = [m.upper() for m in motifs]

        if not is_valid_sequence(sequence):
            raise ValueError(f"Sequence has invalid characters: {sequence}")

        for motif in motifs:
            if not is_valid_sequence(motif):
                raise ValueError(f"The motif has invalid characters: {motif}")

        for key in ("match_score", "mismatch_score", "insertion_score", "deletion_score"):
            value = kwargs.get(key, 0)
            if type(value) is not int or abs(value) > 1000:
                raise ValueError(f"{key} must be an integer between -1000 and 1000: {value}")

        if self.mode == "DP_CY":
            return decompose_cy(sequence, motifs, kwargs)
        elif self.mode == "DP":
            return self._decompose_dp(sequence, motifs, **kwargs)
        else:
            return self._decompose_hmm(sequence, motifs, **kwargs)

    @staticmethod
    def _decompose_dp(
        sequence,
        motifs,
        **kwargs,
    ) -> list:
        """
        Decompose sequence into motifs using dynamic programming

        :param sequence: a string of VNTR sequence
        :param motifs: a list of motif strings composed of nucleotide strings
        :param **kwargs:
        valid keywords are the following:
        match_score: a score for match
        mismatch_score: a score for mismatch
        min_score_threshold: a minimum score of the alignment.

        :return: A list of decomposed motifs
        """

        """
        Let s[i,m,j] be the best parse of the sequence prefix s[1..i],
        where the i-th character is matched to the j-th character of motif m.
        Interesting case is when j=1 (1-st index of the motif)

        # Recurrence formulation

        # Boundary case
        For all m,
            if j = 0,
                s[0][m][0] = match_score if sequence[0] == motif[0] else mismatch_score
            if j != 0,
                s[0][m][j] = s[0][m][j-1] + insertion_score

        s[i,m,j] =
        1. if j = 1
                   max(max_m'( s[i-1, m', len(m')] ) + match )
                      (s[i-1, m, 1] + indel               )
        2. otherwise
                      ( s[i-1, m, j-1] + match    )
                   max( s[i-1, m, j]   + deletion )
                      ( s[i, m, j-1]   + insertion )


        # Solution
        The best parsing score: max over m of s[len(sequence), m, len(m)] (a full last motif), and over
        m and 1 <= j < len(m) of s[len(sequence), m, j] - j * max(0, match + deletion - mismatch)
        (a partial last motif; see the backtracking step for the penalty)

        # Proof
        - i = 1, by definition
        - let i >= 2, j >= 2, assume that s[i][m][j] have been computed correctly.
        - We are claiming that the formulation for s[i, m, j] is the best answer
        """

        def _check_if_dp_parameters_are_valid(**kwargs):
            valid_keys = {
                "match_score",
                "mismatch_score",
                "insertion_score",
                "deletion_score",
                "min_score_threshold",
                "verbose",
            }
            for k, v in kwargs.items():
                if k not in valid_keys:
                    raise KeyError(f"Invalid keyword: {k}")
                if "score" in k:
                    if not isinstance(v, (int, float)):
                        raise ValueError(f"Invalid value {k}: {v}")
                if "verbose" == k:
                    if not isinstance(v, bool):
                        raise ValueError(f"Invalid value type. {k}: {v}")

        _check_if_dp_parameters_are_valid(**kwargs)

        # Parameter setting
        match_score = kwargs.get("match_score", 1)
        mismatch_score = kwargs.get("mismatch_score", -1)
        insertion_score = kwargs.get("insertion_score", -1)
        deletion_score = kwargs.get("deletion_score", -1)
        min_score_threshold = kwargs.get("min_score_threshold", float("-inf"))
        verbose = kwargs.get("verbose", False)

        # Define s[i, m, j]
        # numpy array doesn't allow to have different length array
        # Use a largest length of motifs to build a 3D square-like array
        # 0 <= i <= n: count: n+1
        # 0 <= m < len(motifs) - 1: count: len(motif)
        # 0 <= j <= len(m): count: len(m)+1
        max_motif_length = len(max(motifs, key=len))
        if verbose:
            logger.info("Motifs used for decomposition: %s", ",".join(motifs))
            logger.info("Max motif length %s", max_motif_length)

        s = np.zeros((len(sequence) + 1, len(motifs), max_motif_length + 1))
        backtrack = np.zeros((len(sequence) + 1, len(motifs), max_motif_length + 1), dtype=object)

        # Boundary cases, when i = 0 or j = 0
        for m, motif in enumerate(motifs):
            for i in range(len(sequence) + 1):
                for j in range(len(motif) + 1):
                    if i == 0 and j == 0:
                        s[0, m, 0] = 0
                        backtrack[0, m, j] = (0, m, 0)
                    elif i == 0 and j != 0:
                        s[0, m, j] = s[0, m, j - 1] + insertion_score
                        backtrack[0, m, j] = (0, m, j - 1)
                    elif i != 0 and j == 0:
                        s[i, m, 0] = s[i - 1, m, 0] + insertion_score
                        backtrack[i, m, 0] = (i - 1, m, 0)

        # Normal cases, if i != 0
        # Note that sequence and motif are 1-based, but the DP table is 0-based.
        for i in range(1, len(sequence) + 1):
            for m, motif in enumerate(motifs):
                for j in range(1, len(motif) + 1):
                    # print(f'motif: {motif}, i:{i}, m:{m}, j:{j}')
                    if j == 1:
                        if i == 1:
                            from_diagonal = (
                                s[i - 1, m, j - 1] + match_score
                                if sequence[i - 1] == motif[j - 1]
                                else s[i - 1, m, j - 1] + mismatch_score
                            )
                            from_m_left = s[i - 1, m, j] + insertion_score
                            from_m_up = s[i, m, j - 1] + deletion_score

                            # s[1][m][1]
                            s[i, m, j] = max(from_diagonal, from_m_left, from_m_up)
                            argmax_index = np.argmax([from_diagonal, from_m_left, from_m_up])

                            if argmax_index == 0:  # max from end
                                backtrack[i][m][j] = (0, m, 0)
                            elif argmax_index == 1:  # max from left in the same m
                                backtrack[i][m][j] = (i - 1, m, j)
                            else:  # max from up in the same m
                                backtrack[i][m][j] = (i, m, 0)  # j == 0
                        else:
                            max_motif_val = float("-inf")
                            max_m_index = -1
                            max_j_of_max_m = -1
                            for mi, ms in enumerate(motifs):
                                m_end = s[i - 1, mi, len(ms)]
                                if m_end > max_motif_val:
                                    max_motif_val = m_end
                                    max_m_index = mi
                                    max_j_of_max_m = len(ms)

                            max_from_motif_end = (
                                max_motif_val + match_score
                                if sequence[i - 1] == motif[0]
                                else max_motif_val + mismatch_score
                            )
                            from_m_left = s[i - 1, m, 1] + insertion_score
                            from_m_up = s[i, m, 0] + deletion_score

                            s[i, m, j] = max(max_from_motif_end, from_m_left, from_m_up)
                            """
                                Tie-breaking for max_from_motif_end vs from_m_left
                                np.argmax select the first item if they have the same values
                                Select motif_end when motif_end and from_m_left has the same value

                                In the following example, 2) is preferred.
                                Motif: ACGT, Sequence: ACGT"T"ACGT (Additional T in between the motif)
                                Decomposition 1) ACGT- TACGT
                                Decomposition 2) ACGTT -ACGT
                            """
                            argmax_index = np.argmax([max_from_motif_end, from_m_left, from_m_up])

                            if argmax_index == 0:  # max from motif end
                                backtrack[i, m, j] = (i - 1, max_m_index, max_j_of_max_m)
                            elif argmax_index == 1:  # max from left in the same m
                                backtrack[i, m, j] = (i - 1, m, 1)
                            else:  # max from up in the same m
                                backtrack[i, m, j] = (i, m, 0)
                    else:
                        diagonal = (
                            s[i - 1, m, j - 1] + match_score
                            if sequence[i - 1] == motif[j - 1]
                            else s[i - 1, m, j - 1] + mismatch_score
                        )
                        from_left = s[i - 1, m, j] + insertion_score
                        from_up = s[i, m, j - 1] + deletion_score

                        s[i, m, j] = max(diagonal, from_left, from_up)
                        path = np.argmax([diagonal, from_left, from_up])
                        if path == 0:
                            backtrack[i, m, j] = (i - 1, m, j - 1)
                        elif path == 1:
                            backtrack[i, m, j] = (i - 1, m, j)
                        else:
                            backtrack[i, m, j] = (i, m, j - 1)

        if verbose:
            logger.debug("DP table")
            for i in range(len(sequence) + 1):
                for m in range(len(motifs)):
                    logger.debug("i%s, m%s, %s", i, m, s[i])

            logger.debug("Backtrack table")
            for i in range(len(sequence) + 1):
                for m in range(len(motifs) + 1):
                    logger.debug("i%s, m%s, %s", i, m, backtrack[i])

        # Backtracking - getting decomposed motifs
        # The last motif may end at any position j, not only at its last base, so that a partial copy of the motif
        # at the end of the sequence becomes its own piece instead of being added as insertions to the last full
        # motif. The full ends of all motifs are checked first, so that on a tie a full copy of any motif is
        # preferred. A partial end at position j is penalized by j * (match + deletion - mismatch): the most that a
        # last full copy whose final j bases are substitutions can gain by being read as a shorter copy (its final
        # j bases deleted) followed by a partial copy. So such substitutions do not split the last copy.
        backtrack_start = None
        backtrack_max = min_score_threshold
        for m, motif in enumerate(motifs):
            if backtrack_max < s[len(sequence), m, len(motif)]:
                backtrack_max = s[len(sequence), m, len(motif)]
                backtrack_start = (len(sequence), m, len(motif))
        partial_end_penalty_per_motif_position = max(0, match_score + deletion_score - mismatch_score)
        for m, motif in enumerate(motifs):
            for j in range(len(motif) - 1, 0, -1):
                partial_end_score = s[len(sequence), m, j] - j * partial_end_penalty_per_motif_position
                if backtrack_max < partial_end_score:
                    backtrack_max = partial_end_score
                    backtrack_start = (len(sequence), m, j)

        if backtrack_start is None:
            raise ValueError(f"No good match greater than score threshold of {min_score_threshold}")

        if verbose:
            logger.info("Best score: %s", backtrack_max)

        backtrack_pointer = backtrack_start
        prev_i = -1
        prev_j = -1
        decomposed_motif = ""
        decomposed_motifs = []

        while True:
            if verbose:
                logger.debug("Backtrack pointer %s", backtrack_pointer)
            i, m, j = backtrack_pointer

            if prev_j == 1 and j != 1:  # decompose
                if verbose:
                    logger.debug("Decomposed motif: %s", decomposed_motif[::-1])
                decomposed_motifs.append(decomposed_motif[::-1])
                decomposed_motif = ""
            if prev_i != i and i != 0:  # emitted a symbol and not the start
                decomposed_motif += sequence[i - 1]

            if i == 0 and j == 0:
                break
            backtrack_pointer = backtrack[i, m, j]
            prev_i = i
            prev_j = j

        if verbose:
            logger.info("Input     : %s", "".join(decomposed_motifs[::-1]))
            logger.info("Decomposed: %s", " ".join(decomposed_motifs[::-1]))

        return decomposed_motifs[::-1]

    @staticmethod
    def _build_repeat_finder_hmm(motif, copies=1, has_flanking_sequence=False):
        from pomegranate import DiscreteDistribution, State
        from pomegranate import HiddenMarkovModel as Model

        model = Model(name="RepeatFinderHMM")

        insert_distribution = DiscreteDistribution({"A": 0.25, "C": 0.25, "G": 0.25, "T": 0.25})
        if has_flanking_sequence:
            start_random_matches = State(insert_distribution, name="start_random_matches")
            end_random_matches = State(insert_distribution, name="end_random_matches")
            model.add_states([start_random_matches, end_random_matches])

        last_end = None
        for repeat in range(1, copies + 1):  # 1-based index
            insert_states = []
            match_states = []
            delete_states = []
            for i in range(len(motif) + 1):  # I0 to IN
                insert_states.append(State(insert_distribution, name="I%s_%s" % (i, repeat)))

            for i in range(len(motif)):  # M1 to MN
                distribution_map = dict({"A": 0.01, "C": 0.01, "G": 0.01, "T": 0.01})
                distribution_map[motif[i]] = 0.97
                match_states.append(State(DiscreteDistribution(distribution_map), name="M%s_%s" % (str(i + 1), repeat)))

            for i in range(len(motif)):  # D1 to DN
                delete_states.append(State(None, name="D%s_%s" % (str(i + 1), repeat)))

            unit_start = State(None, name="unit_start_%s" % repeat)
            unit_end = State(None, name="unit_end_%s" % repeat)
            model.add_states(insert_states + match_states + delete_states + [unit_start, unit_end])
            last = len(delete_states) - 1

            if repeat == 1:  # The first repeat
                # If the sequence contains flanking sequences, we use random match states to distinguish them from TR seq
                if has_flanking_sequence:
                    model.add_transition(model.start, unit_start, 0.5)
                    model.add_transition(model.start, start_random_matches, 0.5)
                    model.add_transition(start_random_matches, unit_start, 0.5)
                    model.add_transition(start_random_matches, start_random_matches, 0.5)
                else:
                    model.add_transition(model.start, unit_start, 1)
            else:  # connect the previous unit end to unit start
                if has_flanking_sequence:
                    model.add_transition(last_end, unit_start, 0.5)
                else:
                    model.add_transition(last_end, unit_start, 1)

            if has_flanking_sequence:
                model.add_transition(unit_end, end_random_matches, 0.5)

            if repeat == copies:  # The last repeat
                if has_flanking_sequence:
                    model.add_transition(unit_end, model.end, 0.5)
                    model.add_transition(end_random_matches, end_random_matches, 0.5)
                    model.add_transition(end_random_matches, model.end, 0.5)
                else:
                    model.add_transition(unit_end, model.end, 1)

            model.add_transition(unit_start, match_states[0], 0.98)
            model.add_transition(unit_start, delete_states[0], 0.01)
            model.add_transition(unit_start, insert_states[0], 0.01)

            model.add_transition(insert_states[0], insert_states[0], 0.01)
            model.add_transition(insert_states[0], delete_states[0], 0.01)
            model.add_transition(insert_states[0], match_states[0], 0.98)

            model.add_transition(delete_states[last], unit_end, 0.99)
            model.add_transition(delete_states[last], insert_states[last + 1], 0.01)

            model.add_transition(match_states[last], unit_end, 0.99)
            model.add_transition(match_states[last], insert_states[last + 1], 0.01)

            model.add_transition(insert_states[last + 1], insert_states[last + 1], 0.01)
            model.add_transition(insert_states[last + 1], unit_end, 0.99)

            for i in range(0, len(motif)):
                model.add_transition(match_states[i], insert_states[i + 1], 0.01)
                model.add_transition(delete_states[i], insert_states[i + 1], 0.01)
                model.add_transition(insert_states[i + 1], insert_states[i + 1], 0.01)
                if i < len(motif) - 1:
                    model.add_transition(insert_states[i + 1], match_states[i + 1], 0.98)
                    model.add_transition(insert_states[i + 1], delete_states[i + 1], 0.01)

                    model.add_transition(match_states[i], match_states[i + 1], 0.98)
                    model.add_transition(match_states[i], delete_states[i + 1], 0.01)

                    model.add_transition(delete_states[i], delete_states[i + 1], 0.01)
                    model.add_transition(delete_states[i], match_states[i + 1], 0.98)

            last_end = unit_end

        model.bake(merge="None")  # Not merging silent states

        return model

    def _decompose_hmm(self, sequence, consensus_motif, **kwargs):
        """
        Decompose sequence into motifs using a HMM
        :param sequence: a string of VNTR sequence
        :param consensus_motif: A motif sequence
        :param **kwargs:

        1. repeat_count: If not specified, use estimated repeat count based on the sequence and motif length
        2. has_flanking_sequence: If true, use additional nodes in the HMM to identify flanking regions
        3. verbose

        :return: A list of decomposed motifs
        """

        def _check_if_hmm_parameters_are_valid(**kwargs):
            valid_keys = {"repeat_count", "has_flanking_sequence", "verbose"}
            for k, v in kwargs.items():
                if k not in valid_keys:
                    raise KeyError(f"Invalid keyword: {k}")
                if "repeat_count" in k:
                    if not isinstance(v, int):
                        raise ValueError(f"Invalid value {k}: {v}")
                if "has_flanking_sequence" in k or "verbose" == k:
                    if not isinstance(v, bool):
                        raise ValueError(f"Invalid value {k}: {v}")

        _check_if_hmm_parameters_are_valid(**kwargs)

        # Parameter setting
        repeat_count = kwargs.get("repeat_count", None)
        has_flanking_sequence = kwargs.get("has_flanking_sequence", False)
        verbose = kwargs.get("verbose", False)

        # if consensus_motif is None:
        #     #TODO Find a motif using TRF
        #     consensus_motif = find_motif_using_TRF(sequence)

        if repeat_count is None:
            repeat_count = round(len(sequence) / len(consensus_motif))

        if verbose:
            logger.info("Estimated repeat count %s", repeat_count)
            logger.info("Building HMM...")
            logger.info("motif %s", consensus_motif)
            logger.info("sequence %s", sequence)

        repeat_finder_hmm = self._build_repeat_finder_hmm(consensus_motif, repeat_count, has_flanking_sequence)
        if verbose:
            logger.info("Building HMM done")
        logp, path = repeat_finder_hmm.viterbi(sequence)
        visited_states = [state.name for idx, state in path[1:-1]]
        deomposed_motifs = get_motifs_from_visited_states_and_region(visited_states, sequence)
        if verbose:
            logger.info("logp: %s", logp)
            logger.info("decomposed_motifs: %s", deomposed_motifs)

        return deomposed_motifs
