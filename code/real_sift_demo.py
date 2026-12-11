"""Optional actual SIFT experiment on the drawings or two user images.
Usage: python code/real_sift_demo.py [image1 image2]
This is independent of the controlled 80-pair synthetic geometry experiment.
"""
from pathlib import Path
import argparse
import cv2
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('images',nargs='*');args=p.parse_args()
if len(args.images) not in (0,2): p.error('Supply zero or two image paths.')
paths=args.images or [str(ROOT/'assets/camera1.png'),str(ROOT/'assets/camera2.png')]
images=[cv2.imread(x) for x in paths]
if any(i is None for i in images):raise SystemExit('Could not read images.')
sift=cv2.SIFT_create(); kp=[];ds=[]
for i in images:
    k,d=sift.detectAndCompute(cv2.cvtColor(i,cv2.COLOR_BGR2GRAY),None);kp.append(k);ds.append(d)
if any(d is None or len(d)<2 for d in ds):raise SystemExit('Not enough detected features.')
bf=cv2.BFMatcher(cv2.NORM_L2)
def ratio(a,b):return {m.queryIdx:m for candidates in bf.knnMatch(a,b,k=2) if len(candidates)==2 for m,n in [candidates] if m.distance<.8*n.distance}
forward=ratio(ds[0],ds[1]);reverse=ratio(ds[1],ds[0]);matches=[m for m in forward.values() if m.trainIdx in reverse and reverse[m.trainIdx].trainIdx==m.queryIdx]
print('Actual SIFT keypoints:',[len(k) for k in kp],'; mutual ratio-test matches:',len(matches))
out=ROOT/'assets'/'real_sift_matches.png'
if len(matches)>=8:
    a=np.float32([kp[0][m.queryIdx].pt for m in matches]);b=np.float32([kp[1][m.trainIdx].pt for m in matches]);F,mask=cv2.findFundamentalMat(a,b,cv2.FM_RANSAC,1.,.999)
    if F is not None and mask is not None:
        matches=[m for m,v in zip(matches,mask.ravel()) if v];print('Geometrically verified matches:',len(matches))
img=cv2.drawMatches(images[0],kp[0],images[1],kp[1],matches,None,flags=cv2.DrawMatchesFlags_NOT_DRAW_SINGLE_POINTS);cv2.imwrite(str(out),img);print('Wrote',out)
