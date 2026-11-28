import argparse
import logging

from khipu import __version__  # This is installed module version, not the one in khipu/__init__.py
# Backward compatibility: khipu <= 2 exposed everything in khipu.extended from this module.
from .extended import *  # noqa: F401,F403
from .extended import khipu_annotate


def _str2bool(value):
    '''Parse --ratio values. Before v3, any non-empty value (even "False") meant True.'''
    v = str(value).strip().lower()
    if v in ('1', 'true', 't', 'yes', 'y', 'on'):
        return True
    if v in ('0', 'false', 'f', 'no', 'n', 'off'):
        return False
    raise argparse.ArgumentTypeError(f"expected true/false, got {value!r}")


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
    parser.add_argument('-r', '--regular', action='store_true',
            help='toggle on if there is no isotopic labeled sample')
    parser.add_argument('--ratio', nargs='?', const=True, default=False, type=_str2bool,
                        help='enforce isotopic abundance ratios; `--ratio` or `--ratio true`')
    parser.add_argument('--log', default='khipu.log',
                        help='file for diagnostic messages (default khipu.log)')

    args = parser.parse_args()
    # The library does not configure logging; the CLI writes diagnostics to a file, as before.
    logging.basicConfig(filename=args.log, level=logging.INFO)
    khipu_annotate(args)


#
# -----------------------------------------------------------------------------
#
if __name__ == '__main__':
    
    main()
