# Lists which booster feature lists of the legacy model contain the function type feature
import sys
from structguy.util import loadModel
res = loadModel(sys.argv[1])
booster_list = res[0]
for i, (booster, feats) in enumerate(booster_list):
    ft = [f for f in feats if 'Function Type' in f]
    print(i, len(feats), ft)
