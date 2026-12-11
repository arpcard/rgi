import pytest
import os
import json
import subprocess as sp
from app.MainBase import MainBase

inputs = "inputs/"
outputs = "outputs/"
alignment_tool = "diamond"
# Get the full path to the script file
script_path = os.path.abspath(__file__)
# Get the directory containing the script
script_dir = os.path.dirname(script_path)
working_directory = script_dir

# Run all tests with
# pytest test_8.py -v -rxs --color=auto --durations=0
# or
# pytest test_.py -v -rxs --color=auto --durations=0 -k "protein"


@pytest.fixture
def rgi():
    return MainBase(api=True)


def run_rgi(rgi, read_one, read_two, aligner, threads, output_file):
    parser = rgi.bwt_args()
    rgi.bwt_run(parser.parse_args([
        '--read_one', read_one,
        '--read_two', read_two,
        '--aligner', aligner,
        '--threads', threads,
        '--output_file', output_file,
        # '--clean',
        '--debug'
    ]))


def run_rgi_single(rgi, read_one, aligner, threads, output_file):
    parser = rgi.bwt_args()
    rgi.bwt_run(parser.parse_args([
        '--read_one', read_one,
        '--aligner', aligner,
        '--threads', threads,
        '--output_file', output_file,
        # '--clean',
        '--debug'
    ]))


def check_gene(gene):
    if gene == "tet(Q)":
        return True
    else:
        return False


# TODO:: finish tests


def _test_rgi_bwt_RNAME_kma():
    pass

# TODO:: finish tests


def _test_rgi_bwt_RNAME_bowtie2():
    pass

# TODO:: finish tests


def _test_rgi_bwt_RNAME_bwa():
    pass
