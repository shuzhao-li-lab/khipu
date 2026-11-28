import argparse
import logging
import sys

from khipu import __version__  # This is installed module version, not the one in khipu/__init__.py
# Backward compatibility: khipu <= 2 exposed everything in khipu.extended from this module.
from .extended import *  # noqa: F401,F403
from .extended import khipu_annotate
from .parameters import DEFAULT_WORKFLOW, WORKFLOW_SYNONYMS, WORKFLOWS, normalize_workflow


def _str2bool(value):
    '''Parse --ratio values. Before v3, any non-empty value (even "False") meant True.'''
    v = str(value).strip().lower()
    if v in ('1', 'true', 't', 'yes', 'y', 'on'):
        return True
    if v in ('0', 'false', 'f', 'no', 'n', 'off'):
        return False
    raise argparse.ArgumentTypeError(f"expected true/false, got {value!r}")


def _workflow_arg(value):
    '''argparse type for --workflow: normalized name (asari style), or an error listing choices.'''
    name = normalize_workflow(value)
    if name is None:
        raise argparse.ArgumentTypeError(
            f"unknown workflow {value!r}; choose from {', '.join(WORKFLOWS)} "
            f"(synonyms: {', '.join(f'{k} for {v}' for k, v in WORKFLOW_SYNONYMS.items())})")
    if name != value:
        print(f"Workflow {value} is run as {name}.")
    return name


def list_workflows():
    '''Print available workflows (use with --workflow).'''
    print("Available workflows (use with --workflow):\n")
    for name, description in WORKFLOWS.items():
        print(f"  {name:<9}{description}\n")
    print("Synonyms: " + ', '.join(f"{k} for {v}" for k, v in WORKFLOW_SYNONYMS.items())
          + "; names are case insensitive, '-', '_' and spaces ignored.")
    print(f"Default workflow: {DEFAULT_WORKFLOW}")


def run_dashboard(path, port=0, show=True):
    '''Launch the khipu dashboard on a results JSON file (`khipu --viz`).'''
    try:
        from .dashboard import dashboard
    except ImportError as e:
        sys.exit("The khipu dashboard needs optional libraries (%s). "
                 'Install them with: pip install "khipu-metabolomics[viz]"' % e)
    try:
        dashboard(path, port=port, show=show)
    except (OSError, ValueError) as e:
        sys.exit(f"Error: {e}")


def main():
    '''
    khipu, annotating metabolomics features to empCpds
    '''
    print("\n\n~~~~~~~ Hello from Khipu (%s) ~~~~~~~~~\n" %__version__)

    parser = argparse.ArgumentParser(description='khipu, annotating metabolomics features to empCpds')
    parser.add_argument('-v', '--version', action='version', version=__version__, 
            help='print version and exit')
    parser.add_argument('-m', '--mode', default='pos', choices=['pos', 'neg'],
            help='mode of ionization, pos or neg')
    parser.add_argument('--ppm', default=5, type=float, 
            help='mass precision in ppm (part per million), same as mz_tolerance_ppm')
    parser.add_argument('--rtol', default=2, type=float, 
            help='tolerance of retention time match, arbitrary unit dependent on preprocessing tool')
    
    parser.add_argument('-i', '--input', 
            help='input file as feature table')
    parser.add_argument('-s', '--start',  default=3, type=int,
            help='start column for intensity in input table')
    parser.add_argument('-e', '--end',  default=6, type=int,
            help='end column for intensity in input table')
    parser.add_argument('-o', '--output', 
            help='prefix of output files')
    parser.add_argument('--workflow', default=DEFAULT_WORKFLOW, type=_workflow_arg,
            help='regular (natural isotopes only, default) or tracing (isotope tracing, '
                 'e.g. 13C labeled samples); see --list_workflows')
    parser.add_argument('--list_workflows', action='store_true',
            help='print available workflows and exit')
    parser.add_argument('-r', '--regular', action='store_true',
            help='same as --workflow regular (the default; kept for compatibility)')
    parser.add_argument('--ratio', nargs='?', const=True, default=False, type=_str2bool,
                        help='regular workflow only: enforce the abundance ratio ranges of '
                             'the isotope search patterns; `--ratio` or `--ratio true`. '
                             'Ignored for tracing')
    parser.add_argument('--viz', metavar='RESULTS_JSON',
                        help='open a dashboard of khipugrams for khipu results (the .json output); '
                             'needs pip install "khipu-metabolomics[viz]"')
    parser.add_argument('--port', type=int, default=0,
                        help='port for --viz (default: any free port)')
    parser.add_argument('--log', default='khipu.log',
                        help='file for diagnostic messages (default khipu.log)')

    args = parser.parse_args()
    if args.list_workflows:
        list_workflows()
        return
    if args.viz:
        run_dashboard(args.viz, port=args.port)
        return
    if args.regular and args.workflow != 'regular':
        parser.error('-r/--regular conflicts with --workflow %s' % args.workflow)
    if not args.input:
        parser.error('the following argument is required: -i/--input')
    if args.ratio and args.workflow == 'tracing':
        print("Warning: --ratio is only used in the regular workflow; ignored for tracing. "
              "Labeled isotopologues can have any ratio; filter ratios after khipus are "
              "constructed (see README).")
        args.ratio = False
    # The library does not configure logging; the CLI writes diagnostics to a file, as before.
    logging.basicConfig(filename=args.log, level=logging.INFO)
    khipu_annotate(args)


#
# -----------------------------------------------------------------------------
#
if __name__ == '__main__':
    
    main()
