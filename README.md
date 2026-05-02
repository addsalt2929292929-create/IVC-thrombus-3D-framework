# IVC Tumor Thrombus 3D Framework

**Three-dimensional visualization of Mayo classification through compartment-based segmentation of inferior vena cava tumor thrombus**

An open-source framework that quantifies the Mayo classification of IVC
tumor thrombus associated with renal cell carcinoma (RCC) on a
millimeter scale, using 3D Slicer and TotalSegmentator.

---

## Overview

The Mayo classification is decisive for surgical planning of RCC with
IVC tumor thrombus, but it relies on a clinician's visual judgment of
anatomical landmarks and is therefore prone to inter-reader variability
in borderline cases. This framework converts the classification into a
reproducible, voxel-level quantitative measurement.

### Key features

- **Open-source**: runs entirely in 3D Slicer with TotalSegmentator;
  no commercial software required.
- **Automated diaphragmatic dome plane extraction**: derives the dome
  plane from the most superior point of the lower lung lobes' inferior
  border, despite the diaphragm not being directly segmented on
  abdominal CT.
- **Plane-based compartment classification**: every thrombus voxel is
  assigned to the IVC, hepatic, or atrium compartment using two
  landmark planes as cutoffs.
- **Quantitative output**: per-compartment volume and length, signed
  distance from thrombus tip to each landmark (mm), and voxel-wise
  heart-thrombus overlap for objective RA invasion check.
- **Automated Mayo level decision** with transparent rationale.

---

## Requirements

- [3D Slicer](https://www.slicer.org/) version **5.10.0 or later**
- [TotalSegmentator](https://github.com/wasserth/TotalSegmentator)
  Slicer extension (installed via Extension Manager)
- Contrast-enhanced abdominal CT scan in DICOM format
- The Python script in this repository (`mayo_framework.py`)

The framework uses only `numpy` and `vtk`, both of which are already
included in the 3D Slicer Python environment.

---

## Installation

1. Install **3D Slicer 5.10** or later from
   [https://www.slicer.org/](https://www.slicer.org/).
2. Install the **TotalSegmentator** extension via the Slicer Extension
   Manager.
3. Clone or download this repository:
   ```bash
   git clone https://github.com/[YOUR_USERNAME]/IVC-thrombus-3D-framework.git
   ```
4. The script is ready to use; no additional packages are required.

---

## Usage

### Step 1. Prepare the segmentation

Inside 3D Slicer:

1. Load the contrast-enhanced abdominal CT (DICOM).
2. Run **TotalSegmentator** to obtain multi-organ segmentations
   (IVC, kidneys, liver, heart, bilateral lower lung lobes, etc.).
3. Manually segment the tumor thrombus using the **Segment Editor**:
   - Display axial and coronal views simultaneously.
   - Use the paint tool to trace the thrombus boundary slice by slice.
   - Name the resulting segment `total_thrombus`.

### Step 2. Identify the hepatic vein confluence z-coordinate

Scroll to the axial slice where the right, middle, and left hepatic
veins drain into the IVC. Note the **RAS S-coordinate** of that slice
(visible in the Slicer Data Probe or by hovering over the slice). This
is the only manual coordinate required.

### Step 3. Run the framework

Open the Python console in 3D Slicer (`View > Python Console`) and
execute:

```python
exec(open('/path/to/mayo_framework.py').read())

summary = run_framework(
    segmentation_node_name='Segmentation',
    volume_node_name='CT',
    hepatic_vein_z=-150.0,          # replace with your value (mm)
    thrombus_segment='total_thrombus',
    heart_segment='heart',
    right_lower_lobe_segment='inferior lobe of right lung',
    left_lower_lobe_segment='inferior lobe of left lung',
)
```

The script will:

1. Compute the diaphragmatic dome plane from both lower lung lobes.
2. Classify every thrombus voxel into one of three compartments.
3. Compute per-compartment volume, length, and signed distance to each
   landmark.
4. Check for RA invasion via heart-thrombus voxel overlap.
5. Print a complete summary and assign the Mayo level.
6. Optionally create plane nodes in the Slicer scene for visualization.

### Example output

```
======================================================================
Mayo Classification 3D Framework — Result Summary
======================================================================
Hepatic vein plane (z): -150.00 mm
Diaphragm plane (z):    -120.00 mm (from right lower lobe)
Inter-plane gap:         30.00 mm
----------------------------------------------------------------------
Total thrombus:
  Voxel count:   123456
  Volume:        171.41 cm^3
  Length:        144.00 mm
  Tip z:         -126.00 mm
  Tip - hepatic: +24.00 mm
  Tip - diaphr.: -6.00 mm
----------------------------------------------------------------------
     IVC compartment: voxels= 110000  vol= 167.15 cm^3  len=120.00 mm
 HEPATIC compartment: voxels=  13456  vol=   4.26 cm^3  len= 21.00 mm
  ATRIUM compartment: voxels=      0  vol=   0.00 cm^3  len=  0.00 mm
----------------------------------------------------------------------
RA invasion check (heart-thrombus overlap): 0 voxels
==> No RA invasion detected
----------------------------------------------------------------------
Mayo level: III
Rationale:  Hepatic-compartment voxels = 13456, atrium = 0, RA overlap = 0.
======================================================================
```

---

## Naming convention notice

The TotalSegmentator label names may vary slightly across versions.
Adjust the `right_lower_lobe_segment`, `left_lower_lobe_segment`, and
`heart_segment` arguments to match your installation. Common
alternatives include `lung_lower_lobe_right` and `lung_lower_lobe_left`.

---

## Limitations

- Tumor thrombus segmentation is currently performed manually
  (~20-30 minutes per case).
- TotalSegmentator's voxel-level segmentation accuracy on contrast-
  enhanced CT scans should be validated in your local environment
  before clinical application.
- The hepatic vein confluence plane requires a single anatomical
  confirmation by the clinician owing to anatomical variation.
- The RA invasion check uses the whole-heart segment from
  TotalSegmentator (no chamber-level subdivision); a non-zero overlap
  must be visually verified on axial slices.

---

## Citation

If you use this framework in your research, please cite the original
publication:

```
Sung JW, Park TY, Suh J, Park IW. Three-dimensional visualization of
Mayo classification through compartment-based segmentation of
inferior vena cava tumor thrombus using 3D Slicer and TotalSegmentator.
[Journal name]. [Year];[Volume]([Issue]):[Pages].
```

This citation will be updated upon publication.

---

## License

This framework is released under the [MIT License](LICENSE). You are
free to use, modify, and distribute it, including for commercial
purposes, provided that the original copyright and license notice are
preserved.

---

## Contact

For questions, bug reports, or collaboration inquiries, please contact:

- **Il Woo Park, MD** — Department of Urology, Gachon University Gil
  Medical Center  
  E-mail: addsalt29@naver.com
- **Jungyo Suh, MD, PhD** — Department of Urology, Asan Medical Center  
  E-mail: uro_jun@amc.seoul.kr

Or open an issue on this repository.
