"""Portable MVaPRed score-vector inference, research only. No training or network."""
import json
import numpy as np
from scipy.special import expit # expit is a sigmoid function that turns any number into a value between 0 and 1.

SCHEMA='mvapred-ridge-v1'

# Scoring the matrix X. Rows are variants; columns are the 12 features; NaN are missing scores.
# One score per row are returned; NaN for a row with no score at all.
def predict(model, X):
    
    # 1. check the model and input before calculating anything
    if model.get('schema')!=SCHEMA: raise ValueError('Model schema')
    features=model['features']; n=len(features)
    if n!=12 or len(set(features))!=n: raise ValueError('Feature schema')
    X=np.asarray(X,float)
    if X.ndim!=2 or X.shape[1]!=n or np.isinf(X).any(): raise ValueError('Invalid score matrix')

    # Median = value used to fill missing scores, raw_weights = linear weights
    # (n for scores + n for "was missing" flags), beta_weights = 3 calibration weights
    med=np.asarray(model['median'],float); w=np.asarray(model['raw_weights'],float); beta=np.asarray(model['beta_weights'],float)
    intercept=float(model['raw_intercept']); threshold=float(model['threshold']); eps=float(model['epsilon'])

    # parameters must have the right shapes, be finite numbers, and stay in valid ranges
    if med.shape!=(n,) or w.shape!=(2*n,) or beta.shape!=(3,) or not np.isfinite(np.r_[med,w,beta,intercept,threshold,eps]).all() or not 0<=threshold<=1 or not 0<eps<.5 or np.any(beta[1:]<0): raise ValueError('Invalid model parameters')
    
    # 2. Handling missing scores. rows that have no scores get NaN.
    miss=np.isnan(X); ok=~miss.all(1); out=np.full(len(X),np.nan)
    # fill missing scores with the median and append one 0/1 "missing" flag per feature
    Z=np.column_stack([np.where(miss[ok],med,X[ok]),miss[ok].astype(float)])

    # 3. The linear model produces a probability bounded away from 0 and 1 by a small margin epsilon.
    raw=Z@w+intercept; p=np.clip(expit(raw),eps,1-eps)

    # 4. calibration step with 3 beta weights (beta calibration), again clipped by epsilon.
    out[ok]=np.clip(expit(beta[0]+beta[1]*np.log(p)-beta[2]*np.log1p(-p)),eps,1-eps)
    return out
    
# Score one variant from a dict {feature name: number or None}; returns a result dict
def score_one(model,scores):

    # Unknown feature names are not allowed.
    if not isinstance(scores,dict) or set(scores)-set(model['features']): raise ValueError('Unknown feature')
    # None becomes NaN (missing).
    X=np.array([[np.nan if scores.get(f) is None else float(scores[f]) for f in model['features']]])
    # Values must be finite numbers or NaN.
    if any(v is not None and (isinstance(v,bool) or not isinstance(v,(int,float)) or not np.isfinite(v)) for v in scores.values()): raise ValueError('Use finite numbers or null')
    p=predict(model,X)[0]; missing=[f for f,v in zip(model['features'],X[0]) if np.isnan(v)]
    # classification: P/LP-like if the score reaches the threshold, otherwise B/LB-like; no score if all features are missing
    return dict(status='SCORED_RESEARCH_ONLY' if np.isfinite(p) else 'HOLD_ALL_MISSING',score=float(p) if np.isfinite(p) else None,threshold=model['threshold'],classification=('P_LP_LIKE' if p>=model['threshold'] else 'B_LB_LIKE') if np.isfinite(p) else None,missing_features=missing,available_features=12-len(missing),warning='Research score, not a clinical classification or calibrated population risk.')

# Run directly: python ridge_model_v1.py --model model.json --scores scores.json
if __name__=='__main__':
    import argparse
    from pathlib import Path
    ap=argparse.ArgumentParser();ap.add_argument('--model',required=True);ap.add_argument('--scores',required=True,help='JSON file: feature-name to finite number or null');args=ap.parse_args()
    print(json.dumps(score_one(json.loads(Path(args.model).read_text()),json.loads(Path(args.scores).read_text())),indent=2,allow_nan=False))
