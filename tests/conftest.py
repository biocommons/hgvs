import os

import pytest

import hgvs.dataproviders.uta
from hgvs.assemblymapper import AssemblyMapper
from hgvs.extras.babelfish import Babelfish
from hgvs.parsers import Parser
from hgvs.variantmapper import VariantMapper
from support import CACHE


def remove_request_headers(request):
    request.headers = {}
    return request


def remove_response_headers(response):
    response["headers"] = {}
    return response


@pytest.fixture(scope="module")
def vcr_config(request):  # noqa: ARG001
    """See https://pytest-vcr.readthedocs.io/en/latest/configuration/"""
    return {
        "match_on": ["method", "uri"],
        "record_mode": os.environ.get("VCR_RECORD_MODE", "none"),
        "before_record_request": remove_request_headers,
        "before_record_response": remove_response_headers,
    }


_hdp = hgvs.dataproviders.uta.connect(mode=os.environ.get("HGVS_CACHE_MODE", "run"), cache=CACHE)
_parser = Parser()


@pytest.fixture(scope="session", autouse=True)
def parser():
    return _parser


@pytest.fixture(scope="session")
def vm(hdp):
    return VariantMapper(hdp)


@pytest.fixture(scope="session")
def am37(hdp):
    return AssemblyMapper(hdp, assembly_name="GRCh37")


@pytest.fixture(scope="session")
def am38(hdp):
    return AssemblyMapper(hdp, assembly_name="GRCh38")


@pytest.fixture(scope="session")
def hdp():
    return _hdp


@pytest.fixture(scope="session")
def babelfish38(hdp):
    return Babelfish(hdp, assembly_name="GRCh38")


def pytest_report_header(config):  # noqa: ARG001
    env_vars = ["UTA_DB_URL", "HGVS_SEQREPO_URL", "HGVS_CACHE_MODE"]
    rv = [f"{ev}={os.environ.get(ev)}" for ev in sorted(env_vars)]
    rv += [f"hdp={_hdp.url}"]
    rv += [f"{_hdp.seqfetcher.source=}"]
    return "\n".join(rv)


@pytest.fixture(scope="class")
def variant_mapper_setup(request, vm, parser):
    request.cls.vm = vm
    request.cls.hp = parser


@pytest.fixture(scope="class")
def kitchen_sink_setup(request, hdp, parser, am37, am38):
    """
    Adds common fixtures to an instance passed via request.cls.

    For example:

    @pytst.mark.usefixtures("kitchen_sink_setup")
    class MyTest(unittest.TestCase):
        def test_foo(self):
             self.parser.parse(...)

    The class must be subclass of unittest.TestCase

    See https://docs.pytest.org/en/5.3.5/unittest.html#mixing-pytest-fixtures-into-unittest-testcase-subclasses-using-marks

    """

    request.cls.hdp = hdp
    request.cls.parser = parser
    request.cls.am37 = am37
    request.cls.am38 = am38
