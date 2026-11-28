'''
Parameters for a khipu run, in one place::

    from khipu.parameters import KhipuParameters
    from khipu.extended import peaklist_to_khipu_list

    params = KhipuParameters(mode='neg', mz_tolerance_ppm=3, workflow='regular')
    khipu_list, assigned = peaklist_to_khipu_list(peaklist, **params.to_kwargs())

Unless given explicitly, the adduct patterns follow `mode` (positive or negative ionization),
and the isotope patterns follow `workflow`:

    regular : data with naturally occurring isotopes only (default).
    tracing : isotope tracing, i.e. purposely introduced isotopes (e.g. 13C labeling).
'''
import dataclasses
import logging
import typing

from . import ion_patterns

logger = logging.getLogger(__name__)

RATIO_TRACING_NOTE = ("isotope ratio check (--ratio / check_isotope_ratio) applies only to the "
                      "regular workflow; ignored for tracing, where labeled isotopologues can have "
                      "any ratio. Filter ratios after khipus are constructed instead.")

MODES = ('pos', 'neg')

# asari style: workflow names with descriptions; see normalize_workflow()
WORKFLOWS = {
    'regular': 'Regular data, with naturally occurring isotopes only (default). '
               'Isotope search: 13C/12C up to 3 atoms.',
    'tracing': 'Isotope tracing, with purposely introduced isotopes (e.g. 13C labeled samples). '
               'Isotope search: 13C/12C up to 12 atoms. Natural abundance correction '
               '(khipu.analysis) needs the extra: pip install "khipu-metabolomics[tracing]".',
}
DEFAULT_WORKFLOW = 'regular'
# synonyms, after normalize_workflow removes case, '-', '_' and spaces
WORKFLOW_SYNONYMS = {'natural': 'regular', 'labeled': 'tracing', 'labelled': 'tracing',
                     'labeling': 'tracing', 'labelling': 'tracing'}


def normalize_workflow(name):
    '''Return the workflow name in WORKFLOWS for user input, case insensitive, ignoring
    '-', '_' and spaces, with synonyms (WORKFLOW_SYNONYMS), e.g. 'Regular' -> 'regular',
    'labeled' -> 'tracing'. Returns None if not a known workflow.
    '''
    key = str(name).strip().lower().replace('-', '').replace('_', '').replace(' ', '')
    key = WORKFLOW_SYNONYMS.get(key, key)
    return key if key in WORKFLOWS else None


def default_isotope_patterns(workflow):
    '''Default isotope search patterns of a workflow.'''
    if normalize_workflow(workflow) == 'tracing':
        return list(ion_patterns.isotope_search_patterns)
    return list(ion_patterns.isotope_search_patterns[:3])


@dataclasses.dataclass
class KhipuParameters:
    '''Search patterns and tolerances for building khipus from a feature list.

    mode : 'pos' or 'neg' ionization.
    mz_tolerance_ppm : mass tolerance in ppm.
    rt_tolerance : retention time tolerance, in the unit of the feature table.
    isotope_search_patterns : list of (mz_diff, name[, (ratio_min, ratio_max)]);
    None selects the default for `workflow`.
    adduct_search_patterns : list of (mz_diff, name); None selects the default for `mode`.
    extended_adducts : patterns for the extended search after khipus are built.
    check_isotope_ratio : regular workflow only (set to False for tracing): enforce
    ratio_range of isotope patterns, using feature 'height', else 'representative_intensity'.
    charges : charge states to search, in order.
    has_parent_masstrack : features carry 'parent_masstrack_id' (e.g. from asari).
    verbose : print progress.
    workflow : 'regular' (natural isotopes only, default) or 'tracing' (isotope tracing);
    see WORKFLOWS and normalize_workflow().
    '''
    mode: str = 'pos'
    mz_tolerance_ppm: float = 5
    rt_tolerance: float = 2
    isotope_search_patterns: typing.Optional[typing.Sequence] = None
    adduct_search_patterns: typing.Optional[typing.Sequence] = None
    extended_adducts: typing.Sequence = dataclasses.field(
        default_factory=lambda: list(ion_patterns.extended_adducts))
    check_isotope_ratio: bool = False
    charges: typing.List[int] = dataclasses.field(default_factory=lambda: [1, 2, 3])
    has_parent_masstrack: bool = False
    verbose: bool = True
    workflow: str = DEFAULT_WORKFLOW

    def __post_init__(self):
        if self.mode not in MODES:
            raise ValueError(f"mode must be one of {MODES}, got {self.mode!r}")
        workflow = normalize_workflow(self.workflow)
        if workflow is None:
            raise ValueError(f"workflow must be one of {tuple(WORKFLOWS)} "
                             f"(or synonyms {WORKFLOW_SYNONYMS}), got {self.workflow!r}")
        self.workflow = workflow
        if self.check_isotope_ratio and self.workflow == 'tracing':
            logger.warning(RATIO_TRACING_NOTE)
            self.check_isotope_ratio = False
        if self.isotope_search_patterns is None:
            self.isotope_search_patterns = default_isotope_patterns(self.workflow)
        if self.adduct_search_patterns is None:
            self.adduct_search_patterns = list(
                ion_patterns.adduct_search_patterns if self.mode == 'pos'
                else ion_patterns.adduct_search_patterns_neg)
        if not self.mz_tolerance_ppm > 0:
            raise ValueError(f"mz_tolerance_ppm must be > 0, got {self.mz_tolerance_ppm!r}")
        if not self.rt_tolerance >= 0:
            raise ValueError(f"rt_tolerance must be >= 0, got {self.rt_tolerance!r}")
        if not self.charges or any(not isinstance(c, int) or c < 1 for c in self.charges):
            raise ValueError(f"charges must be positive integers, got {self.charges!r}")
        for name in ('isotope_search_patterns', 'adduct_search_patterns', 'extended_adducts'):
            for p in getattr(self, name):
                if len(p) < 2 or not isinstance(p[1], str):
                    raise ValueError(f"{name}: expected (mz_diff, name, ...), got {p!r}")

    def to_kwargs(self, include_mode=True):
        '''Keyword arguments for extended.peaklist_to_khipu_list, or (include_mode=False)
        for epdsConstructor.peaks_to_epdDict, whose mode is set on the constructor.'''
        kw = {
            'isotope_search_patterns': list(self.isotope_search_patterns),
            'adduct_search_patterns': list(self.adduct_search_patterns),
            'extended_adducts': list(self.extended_adducts),
            'mz_tolerance_ppm': self.mz_tolerance_ppm,
            'rt_tolerance': self.rt_tolerance,
            'check_isotope_ratio': self.check_isotope_ratio,
            'charges': list(self.charges),
            'has_parent_masstrack': self.has_parent_masstrack,
            'verbose': self.verbose,
            'workflow': self.workflow,
        }
        if include_mode:
            kw['mode'] = self.mode
        return kw

    def to_dict(self):
        '''JSON-compatible record of the parameters (e.g. to save with results).'''
        return dataclasses.asdict(self)
