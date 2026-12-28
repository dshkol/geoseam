import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import geoseam

ROOT = Path(__file__).resolve().parents[1]
ADJ = np.array([[0,1,1,1],[1,0,0,0],[1,0,0,0],[1,0,0,0]])
EDGES = np.array([[0,1],[0,2],[0,3]])


def test_two_places():
    assert not geoseam.edges_of(np.zeros((2,2)), 2).size


@pytest.mark.parametrize('form', [ADJ.tolist(), ADJ.astype(bool).tolist()])
def test_nested_matrix(form):
    np.testing.assert_array_equal(geoseam.edges_of(form, 4), EDGES)


def test_named_matrix():
    pd = pytest.importorskip('pandas')
    frame = pd.DataFrame(ADJ, index=list('abcd'), columns=list('abcd'))
    np.testing.assert_array_equal(geoseam.edges_of(frame, 4), EDGES)
    with pytest.raises(ValueError):
        geoseam.edges_of(frame.iloc[::-1], 4)


@pytest.mark.parametrize('bad', [
    ADJ * np.nan, np.array([[0.,1.5]]), [[0,1],[0,2],[0,3],[1,2]],
    [[True],[False],[False],[False]], np.ma.array(ADJ, mask=True)
])
def test_ambiguous_or_bad_graph(bad):
    with pytest.raises(ValueError):
        geoseam.edges_of(bad, 4)


@pytest.mark.parametrize('x', [
    np.ma.array([1,2], mask=[True,False]), [1e160,-1e160], [1e-170,0]
])
def test_unusable_values(x):
    with pytest.raises(ValueError):
        geoseam.cost(x, [0,0])


def test_constant_decimal():
    assert geoseam.cost([.1]*3,[0,0,0]) == 0


@pytest.mark.parametrize('options', [
    dict(k=1.5), dict(k=2, lower=np.nan), dict(k=2, upper=-1),
    dict(k=2, seconds=np.nan), dict(k=2, weights=np.ma.array([1]*4,mask=True))
])
def test_bad_options(options):
    with pytest.raises(ValueError):
        geoseam.regions(range(4), EDGES, **({'seconds':.3} | options))


@pytest.mark.skipif(not shutil.which('Rscript'), reason='R unavailable')
@pytest.mark.parametrize('expr', [
    'stopifnot(geoseam_cost(rep(1,4),1:4) == 0)',
    'stopifnot(geoseam_cost(cbind(1:144, .1),rep(1:2,each=72)) == geoseam_cost(1:144,rep(1:2,each=72)))',
    'reject(geoseam(1:4,as.data.frame(A),2,seconds=.3))',
    'reject(geoseam(1:4,nb,2.5,seconds=.3))',
    'reject(geoseam(1:4,nb,1,upper=2,seconds=.3))',
    'reject(geoseam(1:4,nb,2,seconds=.3,solver=fake))',
    'reject(geoseam(1:4,nb,2,seconds=.3,lower=2,solver=fake))',
    'reject(geoseam(1:4,nb,3,seconds=.3,solver=fake))',
])
def test_r_checks(tmp_path, expr):
    fake = tmp_path/'fake'
    labels = '[0,1,1,0]' if 'nb,2,seconds=.3,solver' in expr else '[0,0,0,1]'
    fake.write_text(f'#!/bin/sh\necho "{labels}" > "$6"\n')
    fake.chmod(0o700)
    code = f'''
source("{ROOT}/r/geoseam.R")
A <- matrix(0,4,4)
A[1,2:4] <- A[2:4,1] <- 1
nb <- list(2:4,1,1,1)
fake <- "{fake}"
reject <- function(x) stopifnot(inherits(try(x,silent=TRUE),"try-error"))
{expr}
'''
    subprocess.run(['Rscript','--vanilla','-e',code], check=True,
                   env={**os.environ,'GEOSEAM_BIN':geoseam._binary()})


@pytest.mark.parametrize('options,message', [
    (dict(k=(2,3), lower=3), 'total weight'),
    (dict(k=(1,2), upper=1.5), 'total weight'),
    (dict(k=2, upper=3, weights=[4,0,1,1]), 'place 0'),
])
def test_impossible_weight_diagnostics(options, message):
    with pytest.raises(RuntimeError, match=message):
        geoseam.regions(range(4), EDGES, seconds=.3, **options)


@pytest.mark.skipif(not shutil.which('Rscript'), reason='R unavailable')
def test_r_diagnostics_and_labels(tmp_path):
    fake = tmp_path/'bad-labels'
    fake.write_text('#!/bin/sh\necho "[0,1.5,0,0]" > "$6"\n')
    fake.chmod(0o700)
    code = f'''
source("{ROOT}/r/geoseam.R")
nb <- list(2:4,1,1,1)
message_of <- function(...) tryCatch({{geoseam(1:4,nb,2,seconds=.3,...); ""}},error=conditionMessage)
stopifnot(grepl("labels", message_of(solver="{fake}")),
          grepl("total weight", message_of(lower=3)),
          grepl("total weight", message_of(upper=1.5)),
          grepl("place 1", message_of(weights=c(4,0,1,1),upper=3)))
'''
    subprocess.run(['Rscript','--vanilla','-e',code], check=True,
                   env={**os.environ,'GEOSEAM_BIN':geoseam._binary()})
