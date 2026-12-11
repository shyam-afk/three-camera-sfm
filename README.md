# From Pixels to 3D: Structure-from-Motion with Three Cameras

**A visual, mathematical and interactive introduction to the classical SfM pipeline behind COLMAP.**

Start with a pinhole camera, end with a reconstructed point cloud. No prior knowledge of multi-view geometry is required; basic vectors, trigonometry and matrix multiplication are enough. The same three-camera example ties the chapters together.

![Three views of the same synthetic house, tree and car, with ninety marked observations in each image](assets/three_views.png)

> **Interactive edition:** open [`docs/index.html`](docs/index.html) in a browser after cloning or downloading the repository. For a public browser link, enable GitHub Pages from the `main` branch, `/docs` folder (Settings → Pages). The ordinary GitHub README is static: GitHub does not execute arbitrary JavaScript embedded in Markdown. The lab is therefore a separate, self-contained website, with no CDN, server or API requirement. It works locally, including by double-clicking `docs/index.html`.

## What we will actually reconstruct

| Stage | Computed teaching experiment |
|---|---:|
| Images | 3 (640 × 480 pixels) |
| Observations per image | 90 |
| Tentative matches, camera 1–2 | 80 |
| RANSAC inliers | 76 |
| Initial reconstructed landmarks | 76 |
| Camera 3 correspondences used by PnP | 60 |
| New landmarks after adding camera 3 | 24 |
| Final reconstructed landmarks | 100 |
| RMS reprojection error before → after bundle adjustment | 0.1517 → 0.0938 px |

**Important experimental distinction.** The house, tree and car are original, stylized perspective drawings from one synthetic scene. The geometry experiment uses projected 3D landmarks with 0.12-pixel Gaussian localization noise, explicitly assigned visibility, 76 correct and four deliberately mismatched two-view pairs. The true 3D coordinates and poses are used to generate the observations, not to fit the reconstruction. Associations for the third image are supplied as synthetic tracks. This makes the numerical example reproducible, not a claim that COLMAP or SIFT extracted exactly 90 points or recovered exactly 100 landmarks from these drawings. The separate optional real-SIFT script demonstrates actual feature extraction and matching. SIFT histogram examples are explicitly simplified. The real COLMAP implementation can use calibrated five-point estimation and other matching/mapping options; this book uses normalized eight-point RANSAC for transparent teaching.

## Contents

1. [Camera model: intrinsics and extrinsics](#chapter-1--how-does-a-camera-see-the-world)
2. [Depth ambiguity, epipolar planes and lines](#chapter-2--where-did-depth-go)
3. [SIFT, matching, RANSAC and the fundamental matrix](#chapter-3--which-pixels-belong-to-the-same-physical-point)
4. [Essential matrix, SVD and camera pose](#chapter-4--how-do-we-extract-rotation-and-translation)
5. [Triangulation: recover 3D coordinates](#chapter-5--recover-the-3d-points)
6. [Add Camera 3: PnP, new points and bundle adjustment](#chapter-6--add-the-third-camera)
7. [Reproduce the experiment](#reproduce-the-experiment)

---

# Chapter 1 — How does a camera see the world?

## 1.1 The pinhole and the similar-triangle equation

Imagine a light ray from the tip of a vertical object passing through a tiny opening. A physical pinhole camera forms an inverted image behind the opening. For the mathematics we use an equivalent **virtual image plane in front of the camera**, avoiding sign reversals. Nothing about the world changes when we choose this convention.

![Pinhole model, similar triangles and virtual image plane](assets/pinhole.svg)

Let the camera center be the origin. Let the point be `(X,Y,Z)`, with X pointing right, Y down, and Z forward. The distance from the pinhole to the virtual image plane is f. On that plane the projected point is `(x,y)` relative to the optical axis. The small and large triangles share an angle and therefore are similar:

```math
\frac{x}{f}=\frac{X}{Z},\qquad \frac{y}{f}=\frac{Y}{Z}.
```

Solving for x and y gives

```math
x=f\frac{X}{Z},\qquad y=f\frac{Y}{Z}.
```

**Why a long focal length zooms in:** hold X, Y, Z and the physical sensor size fixed. Moving the virtual plane farther from the pinhole increases the projected distance from the center proportionally. The same object occupies more of the sensor. A shorter f produces a smaller image, and more of the surrounding scene fits on the sensor. A real lens has an effective focal length, which need not equal the physical lens-to-sensor distance at finite focus; this is the ideal pinhole model.

For example, a two-unit-wide object 10 units away projects to width 100 px at f=500 px, and 200 px at f=1000 px. The actual object has not changed. For a centered 640-pixel-wide image with square pixels, horizontal field of view is

```math
\mathrm{FOV}_x=2\tan^{-1}\left(\frac{640}{2f_x}\right).
```

At f=500 px, this is 65.24°; at f=1000 px, 35.49°. Moving farther away instead reduces projected size because Z increases. Focal length and depth have different physical meanings, even though both affect image scale.

**Interactive lab 1A:** [focal length, principal point and depth](docs/index.html#camera). Move f, then move Z, then change cx and cy. Observe the difference between magnification and translation of the pixel coordinate system.

## 1.2 Why do we add cx and cy?

The physical optical axis meets the sensor at the **principal point**, generally near its center, not necessarily exactly at its center. Digital images count pixels starting at the upper-left corner `(0,0)`, with u rightward and v downward. These are two different origins. We are not saying that the center of the sensor is actually the upper-left corner.

![Pixel origin and principal point](assets/pixel_origin.svg)

Let cx and cy be the coordinates of the principal point, measured from the digital image origin. With pixel pitch sx, sy (physical length per pixel), define fx=f/sx and fy=f/sy. There is one ideal physical focal length f; fx and fy may differ because pixel scales differ. The zero-skew projection equations become

```math
u=f_x\frac{X}{Z}+c_x,\qquad v=f_y\frac{Y}{Z}+c_y.
```

Take P=(4,2,10), fx=fy=500, cx=320, cy=240. Then u=500(4/10)+320=520 and v=500(2/10)+240=340.

Instead of writing both equations separately, we package them in the **intrinsic matrix K**:

```math
K=\begin{bmatrix}f_x&0&c_x\\0&f_y&c_y\\0&0&1\end{bmatrix},\qquad p=\begin{bmatrix}u\\v\\1\end{bmatrix}=K\begin{bmatrix}X/Z\\Y/Z\\1\end{bmatrix}=Kq.
```

q is a normalized direction, and p is a homogeneous pixel. The third component 1 is a normalization convention; **the physical depth Z is not 1**. We can undo the pixel calibration by q=K⁻¹p. Camera distortion is omitted throughout the core example; real images must use an appropriate distortion model or be undistorted first.

## 1.3 Extrinsics: the camera has its own coordinate axes

Intrinsics explain how a camera forms its image, given a point expressed relative to that camera. But the scene may be described relative to a room corner, not the camera center. A fixed world point can therefore have different camera coordinates when the camera moves.

![Shift and rotate a camera relative to a fixed world point](assets/extrinsics.svg)

Let C be the camera center in world coordinates. First subtract C from the world point Pw. Then express that difference in the camera's rotated axes using R (world-to-camera rotation). The complete operation is

```math
P_c=R(P_w-C)=RP_w+t,\qquad t=-RC.
```

R is a 3×3 proper rotation: RᵀR=I, det R=+1. t is the world origin expressed in camera coordinates, not generally the camera's world position. The inverse transformation is Pw=Rᵀ(Pc−t), and C=−Rᵀt.

For a rightward camera yaw of θ around Y (with our X-right/Y-down/Z-forward convention), the world-to-camera rotation is

```math
R_y(\theta)=\begin{bmatrix}\cos\theta&0&-\sin\theta\\0&1&0\\\sin\theta&0&\cos\theta\end{bmatrix}.
```

Why these signs? The new camera right axis in world coordinates is (cosθ,0,−sinθ), so its dot product with a vector gives the new X coordinate. The new forward axis is (sinθ,0,cosθ), so its dot product gives the new Z. We are rotating the coordinate axes, not moving the object.

### Numerical experiment: one fixed point, three camera poses

Same Pw=(4,2,10), K with f=500, c=(320,240).

| Camera arrangement | C | θ | Pc | Pixel |
|---|---|---:|---|---|
| Original | (0,0,0) | 0° | (4,2,10) | (520,340) |
| Shifted right | (2,0,0) | 0° | (2,2,10) | (420,340) |
| Shifted and rotated right | (2,0,0) | 30° | (−3.268,2,9.660) | (150.85,343.52) |

For the last row, first subtract C=(2,0,0), getting (2,2,10). Multiply by R_y(30°):

```math
X_c=2\cos30^\circ-10\sin30^\circ=-3.268,
```
```math
Y_c=2,\quad Z_c=2\sin30^\circ+10\cos30^\circ=9.660.
```

The negative X means the object is now on the camera's left. The object itself did not move. Notice that rotation can change the depth Zc too.

**Interactive lab 1B:** [shift and rotate](docs/index.html#camera). Adjust the camera center and yaw; inspect the resulting R, t, camera coordinates and pixel.

## 1.4 The complete camera projection equation

We now combine the transformations, in the correct order:

```mermaid
flowchart LR
    A[World point Xw,Yw,Zw] --> B[Extrinsics: subtract C and rotate]
    B --> C[Camera point Xc,Yc,Zc]
    C --> D[Divide by Zc]
    D --> E[Intrinsics K]
    E --> F[Pixel u,v]
```

The equivalent compact homogeneous form is

```math
\boxed{Z_c\begin{bmatrix}u\\v\\1\end{bmatrix}=K[R\mid t]\begin{bmatrix}X_w\\Y_w\\Z_w\\1\end{bmatrix}}.
```

K[R|t] is a 3×4 projection matrix, commonly denoted M (we reserve P for a 3D point). The last operation is division by the third component. Extrinsics convert **3D world coordinates to 3D camera coordinates**; intrinsics and perspective division convert those coordinates to **2D pixels**.

---

# Chapter 2 — Where did depth go?

## 2.1 One pixel gives an infinite set of possible points

Suppose Camera 1 has f=500 and c=(320,240). It detects a pixel at (400,280). Undo the intrinsics:

```math
q_1=K^{-1}p_1=(0.16,0.08,1)^T.
```

That direction is known, but its distance is not. Every point below produces exactly the same pixel:

| Depth Z | Possible world point (camera 1 is origin) | Camera 1 pixel |
|---:|---|---|
| 4 | (0.64,0.32,4) | (400,280) |
| 8 | (1.28,0.64,8) | (400,280) |
| 18 | (2.88,1.44,18) | (400,280) |

The entire viewing ray is P(Z)=Zq₁ for Z>0. We do not know which hypothetical point is real. Dividing by Z in the projection equation destroys the absolute distance information. This is a geometric ambiguity, even if a learned model could infer likely depth using visual priors.

## 2.2 Introduce another camera — but do not move it during the experiment

Take Camera 2 with the same intrinsics and C₂=(2,0,0), no rotation, for a first simple example. Camera 1 remains at the origin. Both cameras are stationary. Project each hypothetical position on Camera 1's ray into Camera 2:

```math
u_2=500\frac{0.16Z-2}{Z}+320=400-\frac{1000}{Z},\qquad v_2=280.
```

| Z | Camera 1 pixel | Camera 2 pixel |
|---:|---|---|
| 4 | (400,280) | (150,280) |
| 8 | (400,280) | (275,280) |
| 18 | (400,280) | (344.44,280) |

All possible locations in the second image lie along v₂=280. This line is the **epipolar line**. In general it need not be horizontal.

![A viewing ray, two camera centers, epipolar plane and corresponding image line](assets/epipolar.svg)

## 2.3 Why is the projection a straight line?

The two camera centers C₁, C₂ and one possible point P define a plane (as long as they are not collinear). Moving the *hypothetical point* along the first viewing ray does not change that plane. The plane contains the baseline C₁C₂ and the viewing ray. All rays from C₂ to possible points also belong to this plane. The intersection between this plane and Camera 2's virtual image plane is a straight line. That is the geometrical origin of the epipolar line. Its normal and position depend on both camera poses and intrinsics. Degenerate cases (e.g., pure rotation, ray along the baseline, projection at infinity) require special handling.

**Interactive lab 2A:** [depth and epipolar geometry](docs/index.html#depth). Change the second camera's X/Y displacement and yaw to configure a new arrangement, then keep the camera fixed and vary depth. Notice that changing depth changes only the position along the same predicted line. The browser computes the projections using R, t and K.

**But we don't know the camera poses in SfM!** The drawings above are the forward problem, used to understand what the geometry means. In the inverse problem, we use many tentative 2D matches to estimate the common epipolar geometry without knowing the depth or pose first. Chapter 3 explains how.

---

# Chapter 3 — Which pixels belong to the same physical point?

## 3.1 Three views of a house, tree and car

![Three synthetic views with image-local keypoints](assets/three_views.png)

The computer begins with 2D images, not a labeled list of world points. SIFT independently detects interesting local structures in each image. Some points are seen in all cameras, some in two, and others in only one. A keypoint has a pixel position, characteristic scale and orientation. SIFT does not know the camera's 3D pose, or the physical point's 3D coordinates.

**Interactive lab 3A:** [inspect physical tracks](docs/index.html#sift). Select a track to see where the same synthetic physical landmark appears in each of the three photographs. IDs differ because each image has its own list of keypoints. These associations are known to the simulator for teaching; a real system must infer them from appearance and geometry.

## 3.2 How SIFT detects a stable location

SIFT means Scale-Invariant Feature Transform. Detection and description are distinct steps. SIFT blurs the image at increasing scales using Gaussians, L(x,y,σ)=G(x,y,σ)*I(x,y). The difference between adjacent blurred images approximates scale-normalized Laplacian responses. Candidate extrema are compared with neighbors at the same and adjacent scales; in the classic 3×3×3 neighborhood this means 26 neighbors. Candidates are refined, weak contrast and unstable edge responses are rejected, and a dominant local gradient orientation is assigned. The descriptor is then built in a scale- and orientation-normalized neighborhood. These mechanisms help recognize a structure despite moderate scale, rotation and lighting changes. They do not make SIFT invariant to every viewpoint, occlusion or illumination change.

## 3.3 Where do gradient arrows come from?

A grayscale pixel is an intensity, not a direction. A direction is calculated from neighboring intensities. Consider the highlighted center pixel of this 3×3 patch:

| | Left | Center | Right |
|---|---:|---:|---:|
| Top | 30 | 60 | 90 |
| Middle | 70 | **100** | 130 |
| Bottom | 110 | 140 | 170 |

Using a central difference (omitting a common factor of 1/2), the horizontal gradient is 130−70=60. The downward gradient is 140−60=80. Magnitude = sqrt(60²+80²)=100, angle = atan2(80,60)=53.13° clockwise from the right under our image convention. Equal positive horizontal and vertical gradients give 45°. If both gradients vanish, the direction is undefined and contributes no vote. The actual SIFT convention for orientation can differ in sign; consistency matters.

```math
G_x=I(x+1,y)-I(x-1,y),\qquad G_y=I(x,y+1)-I(x,y-1).
```
```math
m=\sqrt{G_x^2+G_y^2},\qquad \theta=\mathrm{atan2}(G_y,G_x).
```

## 3.4 Why 4 × 4 × 8 = 128?

![SIFT descriptor grid and example orientation histogram](assets/sift.svg)

For intuition, take a 16×16 sampled region around a keypoint. Divide it into 4×4 cells: 16 groups, each containing roughly 4×4 samples in this simplified depiction. For each cell, accumulate gradient magnitude into eight orientation bins spaced by 45°. Suppose four samples have `(angle,magnitude)` equal to (0°,30), (0°,20), (45°,56.57) and (90°,50). The simplified histogram is `[50,56.57,50,0,0,0,0,0]`.

The 16 cells each contribute eight numbers. Concatenate them in a fixed order: 16×8=128. This describes the spatial arrangement of local gradients; it is not a 128-dimensional physical position. Real SIFT rotates the local sampling frame, applies Gaussian weighting, interpolates votes across spatial and orientation bins, L2 normalizes the vector, clips large components (classic threshold 0.2), and renormalizes. Its physical sampling region scales with the keypoint. The interactive version illustrates weighted orientation interpolation and normalization but does not implement the entire SIFT detector or spatial interpolation.

**Interactive lab 3B:** [gradient calculator and 128-value descriptor](docs/index.html#sift). Adjust individual neighbors, click any one of the 16 cells, vary contrast, then expand the full descriptor.

## 3.5 Appearance matching: nearest does not necessarily mean correct

Suppose Camera 1 keypoint 14 has a normalized descriptor a, and two descriptors in Camera 2 are b₃₂ and b₃₃. Euclidean distance is

```math
d(a,b)=\sqrt{\sum_{j=1}^{128}(a_j-b_j)^2}.
```

| Proposed match (illustrative) | Descriptor distance | Interpretation |
|---|---:|---|
| 14 → 32 | 0.20 | Nearest candidate |
| 14 → 33 | 0.31 | Second nearest; might be the true point |

The ratio test compares d₁/d₂=0.645. For an example threshold 0.8, the nearest candidate passes. With 0.20 and 0.21 it would usually fail as ambiguous. Reciprocal matching can additionally require that the chosen pair be each other's preferred partner. Neither test guarantees a correct physical correspondence. A repeating window or fence can produce misleading matches. We keep tentative matches for geometric verification.

**Interactive lab 3C:** [distance and ratio test](docs/index.html#sift). Change both distances to see when a candidate is rejected. These particular distances and IDs are pedagogical, not measured descriptors from our numeric experiment.

## 3.6 The tentative correspondence table

Our synthetic geometry experiment starts with 80 tentative pairs between cameras 1 and 2. The other ten observations per image are not paired at this stage. This table lists the first eight rows from the generated data (not the random subset for every trial):

| Pair | Keypoint, Cam 1 | Keypoint, Cam 2 | Pixel in Cam 1 | Pixel in Cam 2 |
|---:|---:|---:|---|---|
| 1 | 1 | 36 | (300.97, 275.39) | (288.56, 268.81) |
| 2 | 2 | 45 | (337.05, 292.26) | (326.87, 286.72) |
| 3 | 3 | 78 | (404.55, 246.18) | (402.95, 240.52) |
| 4 | 4 | 41 | (393.43, 360.93) | (361.40, 355.67) |
| 5 | 5 | 14 | (228.99, 337.89) | (226.67, 331.00) |
| 6 | 6 | 39 | (336.47, 209.02) | (324.04, 201.71) |
| 7 | 7 | 55 | (334.80, 304.92) | (334.79, 300.37) |
| 8 | 8 | 2 | (374.69, 187.11) | (375.57, 179.91) |

All 80 rows are available in [`data/matches.csv`](data/matches.csv). There are 76 true assignments and four deliberately wrong ones. The fitting routine is not given their truth labels. It sees two arrays of 80 pixel coordinates. Keypoint descriptors helped propose matches in a real pipeline; after matching, geometry primarily uses the pixel coordinates, not the 128 descriptor entries.

## 3.7 What is the fundamental matrix F, and why is there a zero?

A straight line in the second image can be written `a u₂ + b v₂ + c = 0`. Package its coefficients as l₂=(a,b,c)ᵀ. The fundamental matrix transforms a pixel in image 1 into the coefficients of its corresponding epipolar line in image 2:

```math
l_2=Fp_1,\qquad p_1=(u_1,v_1,1)^T.
```

If the second observation p₂ lies on that line, then

```math
p_2^Tl_2=0\quad\Longrightarrow\quad\boxed{p_2^TFp_1=0}.
```

This is a **necessary** condition for a correct match. A wrong point may also lie on the line, so geometry alone cannot guarantee identity. In real data, measured points rarely satisfy this exactly; use a geometric tolerance. Why a single F works for every match? The same two cameras took all the pictures, and their geometry is fixed. Each different first-image pixel generates its own line via that common matrix. We will derive the full geometric origin of F from the essential matrix in Chapter 4; for the moment understand the line equation.

### From one pair to a linear equation

Write F as nine unknown entries, row by row: `(a,b,c,d,e,f,g,h,i)`. Expanding p₂ᵀFp₁ gives

```math
u_2u_1a+u_2v_1b+u_2c+v_2u_1d+v_2v_1e+v_2f+u_1g+v_1h+i=0.
```

For an easy numerical pair p₁=(200,100,1), p₂=(160,100,1), we get

```math
32000a+16000b+160c+20000d+10000e+100f+200g+100h+i=0.
```

Each pair gives one row of A, with entries `[u₂u₁,u₂v₁,u₂,v₂u₁,v₂v₁,v₂,u₁,v₁,1]`. Eight suitable pairs give an 8×9 matrix A. A homogeneous system Af=0 always has the trivial zero solution, which is useless. We instead require ||f||=1 and minimize ||Af||. SVD returns the right singular vector associated with the nullspace (or smallest singular value in an overdetermined case). Reshape to 3×3. F has rank two and is defined only up to nonzero scale; it has seven degrees of freedom. The eight-point method first solves a linear homogeneous problem, then enforces rank two by setting its smallest singular value to zero. It is not the only estimator.

Pixel coordinates can be hundreds of pixels, causing numerical conditioning problems. The **normalized eight-point algorithm** first centers each image's points and scales the mean distance from the origin to sqrt(2). Let transforms T₁, T₂ map pixels to these temporary normalized points. Estimate Fhat there, enforce rank two, and undo normalization via F=T₂ᵀFhat T₁. This is numerical normalization, distinct from camera calibration K⁻¹p.

## 3.8 RANSAC: why not use all 80 immediately?

![RANSAC evaluates every candidate on all tentative pairs](assets/ransac.svg)

A one-to-one appearance match can still be wrong. If we fit all 80 pairs in ordinary least squares, wrong correspondences may distort F. RANSAC (Random Sample Consensus) proposes a model using a small subset, scores that model against all 80 pairs, and repeats.

1. Randomly choose eight pairs (without replacement within a trial).
2. Fit F with the normalized eight-point algorithm.
3. Compute how well each of the 80 pairs obeys that F.
4. Count inliers with a geometric threshold; retain the strongest consensus.
5. Repeat and refine using the inlier set. The example uses 300 trials and a 1-pixel square-root Sampson-error threshold.

**Why the eight sampled pairs are not enough to validate F:** they were used to fit the model. In exact, unconstrained linear fitting their residuals can be zero by construction. Noise and enforcing rank two can change those residuals. The decisive evidence is whether the candidate also explains the other 72 pairs that did not determine it. Even a wrong sample can produce a mathematical F. The wrong model typically has less support from the other observations. The consensus can still be wrong in pathological or highly repetitive scenes.

### How is each match scored?

The raw scalar p₂ᵀFp₁ depends on F's arbitrary scale. The distance from p₂ to its predicted epipolar line l₂=(a,b,c) is |a u₂+b v₂+c|/sqrt(a²+b²). A useful two-sided first-order approximation is the **Sampson error**:

```math
d_S=\frac{|p_2^TFp_1|}{\sqrt{(Fp_1)_1^2+(Fp_1)_2^2+(F^Tp_2)_1^2+(F^Tp_2)_2^2}}.
```

We use this square-root form in pixels (some texts define the squared quantity instead). A pair is counted as an inlier when dS<1 px in this example. The threshold is illustrative and dataset-dependent. Thus **epipolar verification is already inside RANSAC**, not a mandatory second independent rejection stage.

The actual first eight trials of the seeded run are:

| Trial | Pairs used to fit candidate F (1-based indices) | Inliers out of 80 |
|---:|---|---:|
| 1 | 45, 80, 15, 72, 19, 16, 73, 5 | 20 |
| 2 | 68, 62, 38, 12, 1, 9, 25, 67 | 21 |
| 3 | 18, 22, 73, 63, 36, 21, 34, 58 | 61 |
| 4 | 24, 68, 67, 74, 5, 27, 73, 78 | 15 |
| 5 | 59, 61, 17, 4, 51, 62, 71, 57 | 76 |
| 6 | 70, 21, 1, 27, 34, 42, 47, 11 | 29 |
| 7 | 67, 54, 7, 58, 56, 43, 46, 42 | 73 |
| 8 | 10, 17, 49, 74, 72, 73, 63, 38 | 75 |

The refinement gives 76 inliers and four outliers. The final inliers have Sampson errors between 0.0088 and 0.2932 px; the intentionally wrong pairs have much larger errors (104.9–147.5 px). The simulated outliers were deliberately chosen to be easy to distinguish; a real dataset is not guaranteed to be so clean.

**Interactive lab 3D:** [choose a trial, inspect F, and check individual epipolar lines](docs/index.html#sift). Select a trial, then pick pair 1 or 77. Observe which eight pairs were sampled and how many of all 80 obey the model. Select the final F and try the four outliers. You are seeing computed matrices, sampled subsets and errors, not made-up scores.

### A small exact line example

Suppose parallel cameras differ by horizontal translation, with identical intrinsics. An illustrative F (up to scale) is

```math
F=\begin{bmatrix}0&0&0\\0&0&-1\\0&1&0\end{bmatrix}.
```

Take pixel (200,150). Fp₁=(0,−1,150)ᵀ, which is the line −v₂+150=0. Candidate (180,210) gives −60 and is inconsistent; candidate (140,150) gives zero and is geometrically plausible. Neither camera is moved. If the ambiguous candidate was originally discarded by the ratio test, optional **guided matching** may revisit it using the estimated geometry. A point lying on the line is not proof of a correct match. If two candidates both lie on it, additional evidence is needed. In the normal pipeline we can proceed with the verified 76 pairs without recovering all previously discarded observations.

---

# Chapter 4 — How do we extract rotation and translation?

This chapter intentionally goes slowly. Up to now we have F, the inliers, and known intrinsics K₁,K₂. We do **not** know the 3D scene or camera pose. The goal is to find R and the direction of t in the equation P₂=RP₁+t. Camera 1 defines our reference coordinate system: R₁=I, t₁=0. We assume nonzero baseline, usable parallax, calibrated ideal cameras and a static scene.

## 4.1 Removing intrinsics is a change of coordinates, not subtraction

Recall p=Kq, where q=(Xc/Zc,Yc/Zc,1)ᵀ. A point that projects to (420,290) for f=500, c=(320,240), and to (520,340) for f=1000 with the same principal point, has the same q=(0.2,0.1,1)ᵀ in both cameras if they share the same pose. F describes the relation in pixels; E will describe the relation between calibrated rays.

Start from p₂ᵀFp₁=0. Substitute p₁=K₁q₁ and p₂=K₂q₂:

```math
(K_2q_2)^TF(K_1q_1)=q_2^T(K_2^TFK_1)q_1=0.
```

The middle matrix is E, the **essential matrix**:

```math
\boxed{E=K_2^TFK_1},\qquad q_2^TEq_1=0.
```

Why multiply instead of using inverses? Reversing the formula gives F=K₂⁻ᵀEK₁⁻¹. So multiplying from the left by K₂ᵀ and from the right by K₁ cancels exactly those inverse factors. K is not a separate block of entries that we simply erase. We change the coordinate system on both sides of the bilinear constraint.

### A complete numerical multiplication

Take K₁=K₂=K with f=500 and principal point (320,240):

```math
K=\begin{bmatrix}500&0&320\\0&500&240\\0&0&1\end{bmatrix},\quad F=\begin{bmatrix}0&0&0\\0&0&-0.002\\0&0.002&0\end{bmatrix}.
```

First multiply F K₁:

```math
FK_1=\begin{bmatrix}0&0&0\\0&0&-0.002\\0&1&0.48\end{bmatrix}.
```

Then multiply K₂ᵀ from the left:

```math
E=\begin{bmatrix}500&0&0\\0&500&0\\320&240&1\end{bmatrix}\begin{bmatrix}0&0&0\\0&0&-0.002\\0&1&0.48\end{bmatrix}=\begin{bmatrix}0&0&0\\0&0&-1\\0&1&0\end{bmatrix}.
```

This is a simple horizontal example. The actual three-camera experiment uses rotated cameras; its numerical F, K and E are displayed in [lab 4A](docs/index.html#pose).

## 4.2 Why exactly is E = [t]×R?

Here is the missing physical link. Coordinates of the same 3D point in two cameras are related by

```math
P_2=RP_1+t.
```

Express all vectors using Camera 2's axes. The vector t runs from Camera 2's center to Camera 1's center; RP₁ runs from Camera 1's center to the physical point; P₂ runs directly from Camera 2 to the point. By head-to-tail vector addition t+RP₁=P₂. The three vectors are coplanar. This is the epipolar plane from Chapter 2.

![Coplanar vectors and the perpendicular cross product](assets/cross.svg)

A cross product of two vectors in a plane gives a vector perpendicular to that plane. A dot product with any vector lying in that plane is therefore zero. Algebraically, take the cross product with t on both sides of the camera equation:

```math
t\times P_2=t\times(RP_1+t)=t\times RP_1
```

because t×t=0. The vector t×RP₁ is perpendicular to P₂, hence

```math
P_2^T(t\times RP_1)=0.
```

But P₁=Z₁q₁ and P₂=Z₂q₂, where the depths Z₁,Z₂ are unknown. Substitute:

```math
Z_1Z_2\,q_2^T(t\times Rq_1)=0.
```

For visible nonzero depths, divide out Z₁Z₂. Notice that **the unknown depths disappear**:

```math
q_2^T(t\times Rq_1)=0.
```

A cross product with a fixed vector is a linear transformation. For t=(tx,ty,tz), define

```math
[t]_\times=\begin{bmatrix}0&-t_z&t_y\\t_z&0&-t_x\\-t_y&t_x&0\end{bmatrix}.
```

Multiplying this matrix by any 3-vector a gives precisely t×a. It is called a skew-symmetric matrix because [t]×ᵀ=−[t]×. Therefore

```math
q_2^T[t]_\times Rq_1=0.
```

Compare with q₂ᵀEq₁=0. Under suitable nondegenerate geometry, E is proportional to `[t]×R`. We choose a scale convention to write

```math
\boxed{E=[t]_\times R}.
```

There is the origin of the entire formula. Rotation and translation are coupled, not simply stored in separate locations. The same derivation also gives F=K₂⁻ᵀ[t]×RK₁⁻¹. It explains why the line l₂=Fp₁ must contain the corresponding second-image point. When the baseline is zero, E is zero and ordinary two-view translation/depth recovery is not possible.

## 4.3 SVD from first principles: what does a matrix actually do?

A matrix can rotate, reflect, stretch or collapse an input vector. SVD is a factorization that separates these operations. For a real 3×3 matrix A,

```math
\boxed{A=U\Sigma V^T}.
```

U and V have orthonormal columns (orthogonal matrices, potentially including reflections); Σ is diagonal and contains nonnegative singular values, ordered from largest to smallest. Apply from right to left: Vᵀ expresses input in special axes, Σ scales along those axes, U maps the result into output axes. For example Σ=diag(3,1,0) turns a unit sphere into a flat ellipse: the first coordinate is multiplied by 3, the second remains, the third vanishes. The zero singular value identifies a lost direction. A singular value is not itself an angle or a translation.

![A visual interpretation of SVD](assets/svd.svg)

**Interactive lab 4B:** [rotate, stretch, compress and collapse](docs/index.html#pose). Set the second singular value to zero. The circle becomes a line. The browser uses a simple 2D geometric analogue of the general matrix factorization.

### How can we calculate SVD rather than treating it as magic?

Start with A=UΣVᵀ. Multiply by Aᵀ on the right and on the left:

```math
AA^T=U\Sigma^2U^T,\qquad A^TA=V\Sigma^2V^T.
```

This follows from VᵀV=I and UᵀU=I. Therefore the columns of U and V are eigenvectors of AAᵀ and AᵀA, respectively, and each singular value is the square root of its corresponding eigenvalue. The directions must be paired consistently: if σᵢ>0 and vᵢ is a unit eigenvector of AᵀA, compute uᵢ=Avᵢ/σᵢ; complete the orthonormal bases for zero directions. Repeated singular values mean the individual basis vectors are not unique. Practical implementations use stable numerical SVD algorithms rather than explicitly squaring the matrix (which can worsen conditioning). We use NumPy's SVD in the experiment.

## 4.4 Why does the essential matrix have two equal singular values?

Start from E=[t]×R. Rotation preserves length and has RRᵀ=I, so

```math
EE^T=[t]_\times RR^T[t]_\times^T=[t]_\times[t]_\times^T.
```

A vector identity gives

```math
[t]_\times[t]_\times^T=\|t\|^2 I-tt^T.
```

Apply this to the vector t: the result is ||t||²t−t||t||²=0. For any vector perpendicular to t, the ttᵀ term vanishes, leaving ||t||² times that vector. Thus the eigenvalues of EEᵀ are ||t||², ||t||², and 0. Taking square roots, the singular values are

```math
\boxed{\|t\|,\ \|t\|,\ 0}.
```

This is a geometric result, not a coincidence. A cross product with t annihilates the component parallel to t and rotates the perpendicular plane by 90°, scaling it by ||t||. We cannot recover ||t|| in physical metres from two uncalibrated-in-scale photographs: E has arbitrary scale. Normalize to σ=(1,1,0) or enforce (s,s,0) with s the mean of the two leading measured singular values. In noisy estimation, E=K₂ᵀFK₁ will generally not have exactly equal singular values, so project it to the valid essential-matrix manifold.

## 4.5 Extract translation direction from U

All output vectors of E are perpendicular to t because they are cross products with t. This implies tᵀE=0. In other words, t is a vector in the **left nullspace** of E. If E=UΣVᵀ, the third column of U is the left singular vector corresponding to the zero singular value; it spans that nullspace.

```math
\boxed{\hat t=\pm U_{:,3}}.
```

This gives a unit direction, but not its sign or physical magnitude. Don't confuse U's third column with the third column of E, or with the camera center C₂. Translation t is expressed in Camera 2's axes; its center in Camera 1's reference coordinates is C₂=−Rᵀt.

## 4.6 Extract rotation: why does W appear?

Let W be the following fixed 90° rotation about the third coordinate axis:

```math
W=\begin{bmatrix}0&-1&0\\1&0&0\\0&0&1\end{bmatrix},\qquad W^T=\begin{bmatrix}0&1&0\\-1&0&0\\0&0&1\end{bmatrix}.
```

The third coordinate axis here is in the **SVD basis**, not necessarily the world's Z axis. To understand the algebra, set S=diag(1,1,0), J=[e₃]×, where e₃=(0,0,1)ᵀ. Then J=SW=WS and JWᵀ=S. Choose proper orthogonal U,V by flipping their zero-singular directions if needed (this does not affect the projected rank-two E). Because U is a proper rotation, cross products transform as `[U e₃]×=U J Uᵀ`. For t=Ue₃ and R=UWᵀVᵀ,

```math
[t]_\times R=UJU^TUW^TV^T=UJW^TV^T=USV^T.
```

More directly, the middle product is JWᵀ=S. This is why the 90° matrix undoes the perpendicular transformation in the SVD plane. With W instead of Wᵀ, JW=−S on the first two axes. Since E and −E describe the same epipolar constraint, both rotations are candidates:

```math
\boxed{R_a=UWV^T,\qquad R_b=UW^TV^T}.
```

Ensure det(R)=+1; using proper U and V makes both candidates proper. The four combinations (Ra,±t), (Rb,±t) satisfy the same two-view epipolar geometry up to sign. SVD alone does not identify which is physically correct.

## 4.7 Complete hand-calculable example WITH a nonzero rotation

This separate exact example is designed so you can perform each multiplication by hand. Suppose E is already known (estimated from correspondences, then rescaled). Put s=sin30°=0.5 and c=cos30°=0.8660254. Take

```math
E=\begin{bmatrix}0&0&0\\s&0&c\\0&-1&0\end{bmatrix}.
```

We do not assume the unknown pose when decomposing it. First compute EEᵀ=diag(0,1,1). Its eigenvalues are 1,1,0. Choose the corresponding unit eigenvectors as e₂,e₃,e₁, giving

```math
U=\begin{bmatrix}0&0&1\\1&0&0\\0&1&0\end{bmatrix},\qquad\Sigma=\begin{bmatrix}1&0&0\\0&1&0\\0&0&0\end{bmatrix}.
```

For each nonzero singular value, vᵢ=Eᵀuᵢ/σᵢ. Therefore v₁=(s,0,c), v₂=(0,−1,0). Complete with the perpendicular unit vector v₃=v₁×v₂=(c,0,−s). This gives

```math
V^T=\begin{bmatrix}s&0&c\\0&-1&0\\c&0&-s\end{bmatrix}.
```

Multiplying UΣVᵀ yields the original E. Its third U column is (1,0,0), so t may be either (+1,0,0) or (−1,0,0). The two candidate rotations, found by actual multiplication, are

```math
R_a=UWV^T=\begin{bmatrix}c&0&-s\\0&1&0\\s&0&c\end{bmatrix},
```

```math
R_b=UW^TV^T=\begin{bmatrix}c&0&-s\\0&-1&0\\-s&0&-c\end{bmatrix}.
```

Ra is the rightward 30° yaw of Chapter 1. Rb differs by a 180° rotation about the translation direction. We cannot select either just because one seems simpler. We use observations.

**Cheirality worked check.** Suppose one observed normalized pair is q₁=(0.4,0.2,1) and q₂≈(−0.2379,0.1876,1). Solve Z₂q₂=R Z₁q₁+t for each candidate using the measured directions. For the exact q₂ obtained from q₂=normalize(Ra(4,2,10)ᵀ+(−1,0,0)ᵀ), the depths are as follows (rounding in q₂ above is only for display):

| Candidate | R | t | Z₁ | Z₂ | Physical? |
|---|---|---|---:|---:|---|
| 1 | Ra | (+1,0,0) | −10 | −10.660 | No |
| 2 | Ra | (−1,0,0) | 10 | 10.660 | Yes |
| 3 | Rb | (+1,0,0) | 2.456 | −2.618 | No |
| 4 | Rb | (−1,0,0) | −2.456 | 2.618 | No |

The values for Rb follow by equating its Y and Z constraints and solving the X constraint; the two signs exchange the depth signs. In a real run we triangulate many inlier pairs for each candidate and count those with positive depth in both cameras. A valid candidate should put the visible points in front of both cameras. Pure rotation, very small parallax and other degenerate geometries may make this test unreliable. The example has one arbitrary baseline unit, not a measured metre.

## 4.8 Actual decomposition of the three-camera experiment

The experiment's calibrated E has singular values approximately (63.20374, 63.16086, 0). Their magnitude is arbitrary because F was normalized by its Frobenius norm. We replace the two leading values with their average and the third with zero. The third column of U is approximately (−0.99563,−0.09028,−0.02372). After trying four candidates, the positive-depth counts are 0, 0, 76, 0. Candidate 3 is selected, with

```math
R_2\approx\begin{bmatrix}0.992394&0.000259&0.123099\\-0.000302&1.000000&0.000327\\-0.123099&-0.000362&0.992394\end{bmatrix},\qquad t_2\approx\begin{bmatrix}-0.995634\\-0.090284\\-0.023717\end{bmatrix}.
```

The center is C₂≈(0.98511,0.09053,0.14613), not t₂. The recovered yaw is about −7.07°. We arbitrarily fix ||t₂||=1 for reconstruction scale. SVD's individual vectors and candidate numbering may differ under different numerical libraries; the physical result, after resolving signs, should agree.

**Interactive lab 4C:** [inspect actual U, Σ, Vᵀ and select each of the four candidate poses](docs/index.html#pose). The diagram uses the computed points from each hypothesis. Green indicates positive depth in both cameras; red indicates otherwise.

**Key achievement:** we have determined relative camera motion from 2D correspondence constraints, without requiring the unknown 3D coordinates beforehand. The temporary triangulations used to select the pose are the subject of Chapter 5.

---

# Chapter 5 — Recover the 3D points

## 5.1 Triangulation with two parallel cameras

We now know the two camera poses (up to a common scale), K, and the verified 2D pairs. The same physical point lies along both viewing rays. Their intersection determines its estimated 3D location. Unlike the forward illustrations in Chapter 2, we now have the geometry needed to place the rays in a common coordinate system.

![Two viewing rays intersect in 3D](assets/triangulation.svg)

Return to the simple parallel arrangement C₁=(0,0,0), C₂=(2,0,0), with f=500, c=(320,240). Pixel observations are (520,340) and (420,340). From Camera 1: X/Z=0.4 and Y/Z=0.2. From Camera 2: (X−2)/Z=0.2. Substitute X=0.4Z: 0.4Z−2=0.2Z, so Z=10, X=4, Y=2. We obtain **P=(4,2,10)** in our assigned units.

For rectified parallel cameras with common horizontal focal length and baseline B, disparity d=u₁−u₂ and

```math
Z=\frac{f_x B}{d}.
```

The baseline determines scale. Small disparity means far depth and high sensitivity to pixel error. If disparity is zero, the ideal intersection is at infinity (or the arrangement is degenerate). This direct formula is not valid for arbitrary unrectified camera poses.

**Interactive lab 5A:** [move the second pixel and calculate XYZ](docs/index.html#tri). Watch the rays and depth change as disparity changes.

## 5.2 General triangulation with rotation and translation

For each camera j, define Mj=Kj[Rj|tj] and let its rows be m₁ᵀ,m₂ᵀ,m₃ᵀ. From the perspective equations, eliminate the unknown projective scale:

```math
u_j=\frac{m_1^TP_h}{m_3^TP_h},\qquad v_j=\frac{m_2^TP_h}{m_3^TP_h}.
```

Multiply across and rearrange:

```math
(u_jm_3^T-m_1^T)P_h=0,\qquad(v_jm_3^T-m_2^T)P_h=0.
```

Stack these two rows for both cameras into a 4×4 matrix A. Solve AP_h≈0 via the smallest right singular vector, with a nonzero homogeneous solution. Divide the first three entries by the fourth. For more than two cameras, append the corresponding two rows for each camera. This linear DLT triangulation is a useful initializer; real rays are noisy and do not intersect exactly. Nonlinear reprojection minimization may improve the result. Reject negative depth, excessive reprojection error and poor triangulation angle.

The experiment uses this general algorithm, not the simple disparity formula. Its first estimated landmark is approximately (−0.24804,0.46125,6.77947) in the chosen scale. All 76 accepted initial pairs have positive depth and are triangulated.

---

# Chapter 6 — Add the third camera

## 6.1 Why don't we reconstruct three independent point clouds?

With three images, there are up to three possible image pairs: (1,2), (1,3), (2,3). Five images have ten possible pairs. Independent reconstructions can have different arbitrary coordinate systems and scales, and may duplicate physical landmarks. Incremental SfM starts from a suitable initial pair with useful overlap and parallax, then registers more images in the existing reference system. The actual selection is not necessarily the pair with the most matches.

## 6.2 The 3D-to-2D problem (PnP)

We have already reconstructed 76 3D points. The third image contains 90 observations. We find that 60 correspond to existing reconstructed landmarks, by associating its matching keypoints to the existing feature tracks. The simulation supplies these associations; real COLMAP uses verified matches and track associations.

| Stage | Known | Unknown |
|---|---|---|
| Initialize with Cameras 1–2 | 2D-to-2D pairs, K₁,K₂ | relative R,t and 3D points |
| Register Camera 3 | 3D points in reference frame + Camera 3 pixels, K₃ | R₃,t₃ |

For each of the 60 existing points we already know its estimated P_w. We also know its measured pixel in Camera 3. Find the R₃,t₃ that make the projection agree with the observation:

```math
p_{3,i}\sim K_3[R_3\mid t_3]P_{h,i}.
```

This is **Perspective-n-Point (PnP)**. Each observation provides two scalar constraints, so 60 points give 120 constraints on six pose degrees of freedom (with known K₃). Different PnP algorithms require different minimal samples; some have multiple solutions, and degeneracies matter. Robust PnP uses RANSAC to handle wrong associations and refines the pose with reprojection error. Our code calls OpenCV solvePnPRansac with EPnP, followed by iterative refinement. All 60 shared observations pass its inlier test.

![Third camera is registered using existing 3D points, then adds new tracks](assets/incremental.svg)

Camera 3's estimated center is approximately (−0.80865,−0.05431,0.17618) before bundle adjustment, in the same scale as Cameras 1 and 2. The rotation is close to +7°. **PnP does not independently reset the scale.** It inherits the units of the existing 3D model. This is the essential reason incremental SfM works.

**Interactive lab 6A:** [perturb the recovered Camera 3 pose](docs/index.html#third). Blue points are observed pixels; orange points are reprojected existing 3D points. The error increases as the camera moves away from a fitting pose. Reset both sliders to zero to see the estimated pose.

## 6.3 Add points, don't duplicate existing landmarks

Camera 3's 90 observations are divided as follows:

| Observations in Camera 3 | Number | What we do |
|---|---:|---|
| Already triangulated by Cameras 1–2 | 60 | Extend existing tracks; refine coordinates |
| Also seen by Camera 1, not yet triangulated | 12 | Triangulate using Cameras 1 and 3 |
| Also seen by Camera 2, not yet triangulated | 12 | Triangulate using Cameras 2 and 3 |
| Only seen by Camera 3 | 6 | Cannot triangulate from one image |
| Total | 90 | 24 new points |

The point cloud grows from 76 to 100 points. We do not obtain 76+90 points: many observations refer to the same physical landmark. A **feature track** is a set of image-local observations associated with one physical point. A track that is observed in three images constrains one 3D point with three views, not three independent 3D points. Real visibility and track formation are more complicated; an SfM mapper also filters tracks, merges duplicates and may ignore certain two-view tracks depending on settings.

## 6.4 Bundle adjustment: refine camera and point estimates together

All estimated camera poses and 3D points have errors. The original observed pixels are the measurements. Project each estimated point into each camera that observes it, and compare with the actual measured pixel. The residual vector has two components. Bundle adjustment jointly optimizes camera rotations, translations, 3D points (and sometimes intrinsics) to minimize these residuals:

```math
\min_{R_j,t_j,P_i}\sum_{(j,i)\in\mathcal O}\rho\left(\left\|p_{ji}-\pi(K_j(R_jP_i+t_j))\right\|^2\right),
```

where O is the set of observed tracks, π divides by the third coordinate, and ρ is a robust loss (ordinary least squares is used in our clean synthetic example). Rotations must remain proper; the script uses Rodrigues vectors. Fix Camera 1 and the first baseline norm to remove the similarity gauge freedom. If all camera centers and points were scaled together, the projected pixels would not change, so the absolute scale remains unobservable without another source of metric information.

Our run has 260 image observations of the 100 reconstructed landmarks (76 initial ×2, 60 extra existing-track observations, 24×2 new-track observations). Six image-3-only observations and other unmatched measurements are not included. RMS per observation is sqrt(mean(du²+dv²)).

| Metric | Before BA | After BA |
|---|---:|---:|
| RMS reprojection error | 0.1517 px | 0.0938 px |
| Landmark count | 100 | 100 |
| Registered camera count | 3 | 3 |

This is an actual result of the supplied synthetic Python experiment, not an evaluation of COLMAP. BA converged by the parameter-change tolerance. Smaller reprojection error does not guarantee perfect physical geometry; wrong matches, calibration and degenerate motion can still affect the model. In an incremental mapper, local and global BA are also invoked during reconstruction, not just once at the end.

![Final reconstructed synthetic 3D landmarks with three recovered camera poses](assets/reconstruction.png)

**Interactive lab 6B:** [orbit the 3D cloud and toggle before/after bundle adjustment](docs/index.html#third). Download the reconstructed points as [`data/reconstruction.ply`](data/reconstruction.ply) for inspection in CloudCompare or another point-cloud viewer.

## The complete pipeline in one view

```mermaid
flowchart TD
 A[3 overlapping photographs] --> B[SIFT detection and 128-D description]
 B --> C[Appearance matching]
 C --> D[RANSAC: F and inlier correspondences]
 D --> E[Calibrate: E = K2 transpose F K1]
 E --> F[SVD: two rotations and two translation signs]
 F --> G[Cheirality: select physical camera pose]
 G --> H[Triangulate initial 3D points]
 H --> I[Associate Camera 3 pixels with existing 3D points]
 I --> J[PnP and robust pose estimation]
 J --> K[Triangulate additional tracks]
 K --> L[Bundle adjustment and filtering]
 L --> M[3 poses plus sparse 3D cloud]
```

This is sparse SfM, not dense surface completion. The result can initialize multi-view stereo, NeRF or 3D Gaussian Splatting, but those methods perform additional reconstruction/rendering tasks. Three photos may leave large portions of a scene unseen. SfM cannot uniquely reconstruct unobserved surfaces from no evidence.

## Reproduce the experiment

### Option A — No installation: interactive website

Download or clone this repository and open `docs/index.html` directly in your browser. No Python is required for the precomputed labs. For hosting on GitHub, select Settings → Pages → Deploy from a branch → `main` → `/docs` → Save. The resulting Pages site runs the scripts; the ordinary Markdown preview does not. See [GitHub Pages documentation](https://docs.github.com/en/pages/getting-started-with-github-pages/configuring-a-publishing-source-for-your-github-pages-site).

### Option B — Run the numerical geometry yourself

```bash
python -m venv .venv
# Linux/macOS:
source .venv/bin/activate
# Windows PowerShell alternative: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python code/reconstruct.py
python code/real_sift_demo.py
```

The first script generates the three synthetic perspective images, projects the landmarks, adds seeded localization noise, estimates F with 300 eight-point trials, calibrates/decomposes E, selects pose by positive depth, triangulates, registers Camera 3 with PnP, triangulates new points and performs sparse least-squares bundle adjustment. It writes `data/experiment.json`, `data/matches.csv`, `data/reconstruction.ply`, figures, and browser data. The second script independently runs real OpenCV SIFT and descriptor matching on the stylized images (or on your own two images when supplied). Its detected features and matches are separate from the seeded synthetic experiment, so counts will differ. In the tested run (OpenCV 4.13), it detected 270 and 316 keypoints, found 52 mutual ratio-test matches, and retained 38 after geometric verification.

![Actual OpenCV SIFT matches on the first two synthetic drawings](assets/real_sift_matches.png)

### Repository layout

```text
three-camera-sfm/
├── README.md                # complete textbook-style explanation
├── requirements.txt
├── assets/                  # static diagrams, synthetic camera images, point cloud
├── docs/
│   ├── index.html            # interactive browser lab
│   ├── style.css
│   ├── lab.js
│   ├── experiment.js         # computed data, works offline
│   └── assets/               # local copies for GitHub Pages
├── code/
│   ├── reconstruct.py        # complete synthetic numerical experiment
│   └── real_sift_demo.py      # actual SIFT extraction and matching
└── data/
    ├── experiment.json
    ├── matches.csv
    └── reconstruction.ply
```

### Check your understanding

Can you explain why cx is not the optical origin, why t is not the camera center, why RANSAC tests all 80 pairs even though eight were sufficient to fit a candidate, why E has one zero singular value, and why Camera 3 uses PnP instead of independently recovering another arbitrary-scale two-view model? If yes, you understand the backbone of calibrated incremental SfM. As a next exercise, change the synthetic scene or noise level in `code/reconstruct.py`. Its fixed visibility and deliberately easy outlier assumptions may then need adjustment; inspect the inlier and cheirality diagnostics rather than expecting identical counts.

## References and further reading

- David G. Lowe, *Distinctive Image Features from Scale-Invariant Keypoints*, IJCV 2004. [DOI](https://doi.org/10.1023/B:VISI.0000029664.99615.94). SIFT scale-space detection and gradient descriptors.
- Richard Hartley, *In Defense of the Eight-Point Algorithm*, IEEE TPAMI 1997. [DOI](https://doi.org/10.1109/34.601246). Numerical normalization for F estimation.
- Martin A. Fischler and Robert C. Bolles, *Random Sample Consensus*, CACM 1981. [DOI](https://doi.org/10.1145/358669.358692). Robust model estimation.
- Richard Hartley and Andrew Zisserman, *Multiple View Geometry in Computer Vision*, 2nd ed., Cambridge University Press, 2004. [Book website](https://www.robots.ox.ac.uk/~vgg/hzbook/). Epipolar geometry, essential matrix, triangulation and bundle adjustment.
- Johannes L. Schönberger and Jan-Michael Frahm, *Structure-from-Motion Revisited*, CVPR 2016. [Paper](https://openaccess.thecvf.com/content_cvpr_2016/html/Schonberger_Structure-From-Motion_Revisited_CVPR_2016_paper.html). Incremental SfM.
- [COLMAP tutorial](https://colmap.github.io/tutorial.html), [feature extraction and matching](https://colmap.github.io/features.html), [FAQ](https://colmap.github.io/faq.html).
- [OpenCV calib3d documentation](https://docs.opencv.org/4.x/d9/d0c/group__calib3d.html). Essential matrix decomposition, cheirality, PnP and triangulation APIs.

This is an independent educational implementation, not an official COLMAP repository or a benchmark of its performance. All diagrams and synthetic data were produced for this tutorial.
