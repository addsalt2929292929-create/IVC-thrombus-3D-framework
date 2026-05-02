"""
Mayo Classification 3D Visualization Framework
================================================

Open-source framework for compartment-based segmentation and
millimeter-scale quantification of inferior vena cava (IVC) tumor
thrombus associated with renal cell carcinoma (RCC), based on the
Mayo classification.

This script runs inside the 3D Slicer Python environment and assumes
that TotalSegmentator (Slicer extension) has already produced
multi-organ segmentations, and that the tumor thrombus has been
manually segmented and named 'total_thrombus'.

Pipeline
--------
1. Extract the diaphragmatic dome plane from the lower lung lobe
   segmentation (the most superior point of the inferior border).
2. Define the hepatic vein confluence plane from a single clinician
   confirmation (z-coordinate of the axial slice).
3. Classify every thrombus voxel into one of three compartments
   (IVC / hepatic / atrium) using the two planes as cutoffs.
4. Compute per-compartment volume and length, and the signed distance
   from the thrombus tip to each landmark (millimeter scale).
5. Verify right atrial (RA) invasion by computing the voxel-wise
   overlap between the 'heart' segment and the 'total_thrombus'
   segment.
6. Automatically assign the Mayo level based on the above results.

Usage (inside 3D Slicer Python console)
---------------------------------------
    exec(open('/path/to/mayo_framework.py').read())
    run_framework(
        segmentation_node_name='Segmentation',
        volume_node_name='CT',
        hepatic_vein_z=-150.0,   # RAS S-coordinate (mm)
        thrombus_segment='total_thrombus',
        heart_segment='heart',
        right_lower_lobe_segment='inferior lobe of right lung',
        left_lower_lobe_segment='inferior lobe of left lung',
    )

Reference
---------
Sung JW, Park TY, Suh J, Park IW. Three-dimensional visualization
of Mayo classification through compartment-based segmentation of
inferior vena cava tumor thrombus using 3D Slicer and TotalSegmentator.
[Journal name]. [Year];[Vol]([Issue]):[Pages].

License
-------
MIT License. See LICENSE file for details.
"""

import numpy as np

# These imports work inside the 3D Slicer Python environment
try:
    import slicer
    import vtk
    from vtk.util import numpy_support
    SLICER_AVAILABLE = True
except ImportError:
    SLICER_AVAILABLE = False
    print("[WARN] Slicer modules not available. "
          "This script must run inside 3D Slicer.")


# =============================================================================
# 1. Segment voxel extraction
# =============================================================================

def get_segment_voxels_ras(segmentation_node, segment_name, reference_volume):
    """
    Extract all voxels belonging to a given segment, in RAS coordinates.

    Parameters
    ----------
    segmentation_node : vtkMRMLSegmentationNode
        The segmentation node containing all segments.
    segment_name : str
        Name of the target segment (e.g., 'total_thrombus').
    reference_volume : vtkMRMLScalarVolumeNode
        Reference volume node for IJK -> RAS transformation.

    Returns
    -------
    voxels_ras : numpy.ndarray, shape (N, 3)
        Coordinates of all voxels of the segment, in RAS space (mm).
    voxel_spacing : tuple of float
        Voxel spacing (x, y, z) in mm.
    """
    if not SLICER_AVAILABLE:
        raise RuntimeError("Slicer is not available.")

    # Get the segment ID by name
    segment_id = segmentation_node.GetSegmentation().GetSegmentIdBySegmentName(
        segment_name)
    if not segment_id:
        raise ValueError(f"Segment '{segment_name}' not found.")

    # Export segment to a labelmap node
    labelmap_node = slicer.mrmlScene.AddNewNodeByClass(
        "vtkMRMLLabelMapVolumeNode")
    slicer.modules.segmentations.logic().ExportSegmentsToLabelmapNode(
        segmentation_node, [segment_id], labelmap_node, reference_volume)

    # Get voxel array (Z, Y, X order in numpy)
    array = slicer.util.arrayFromVolume(labelmap_node)
    indices = np.argwhere(array > 0)  # (N, 3) in (k, j, i) order

    # IJK -> RAS conversion
    ijk_to_ras = vtk.vtkMatrix4x4()
    labelmap_node.GetIJKToRASMatrix(ijk_to_ras)

    voxels_ras = []
    for k, j, i in indices:
        ijk_h = [i, j, k, 1]
        ras_h = [0.0, 0.0, 0.0, 0.0]
        ijk_to_ras.MultiplyPoint(ijk_h, ras_h)
        voxels_ras.append(ras_h[:3])
    voxels_ras = np.array(voxels_ras)

    voxel_spacing = labelmap_node.GetSpacing()  # (x, y, z) mm

    # Cleanup
    slicer.mrmlScene.RemoveNode(labelmap_node)

    return voxels_ras, voxel_spacing


# =============================================================================
# 2. Diaphragmatic dome plane extraction
# =============================================================================

def extract_diaphragm_z(lobe_voxels_ras):
    """
    Estimate the diaphragmatic dome z-coordinate from a single lower
    lung lobe segmentation.

    Algorithm
    ---------
    The diaphragmatic dome is not directly segmented on standard
    abdominal CT. We use the anatomical relationship that the inferior
    border of the lower lung lobe contacts the diaphragmatic dome.

    1. For each (i, j) axial column, find the most inferior voxel
       (minimum S-coordinate) of the lobe segment. The collection of
       these voxels constitutes the lobe's inferior border.
    2. Among the inferior border points, the most superior point
       (maximum S-coordinate) is the location at which the lobe
       contacts the diaphragmatic dome.

    Parameters
    ----------
    lobe_voxels_ras : numpy.ndarray, shape (N, 3)
        RAS coordinates of all voxels of one lower lung lobe.

    Returns
    -------
    diaphragm_z : float
        Estimated z-coordinate (RAS S) of the diaphragmatic dome
        contact point for this lobe.
    """
    # Round x, y to nearest mm for column grouping
    xy = np.round(lobe_voxels_ras[:, :2]).astype(int)
    z = lobe_voxels_ras[:, 2]

    # Build dictionary: (x, y) -> minimum z (inferior border per column)
    column_min_z = {}
    for (x, y), zval in zip(xy, z):
        key = (x, y)
        if key not in column_min_z or zval < column_min_z[key]:
            column_min_z[key] = zval

    if not column_min_z:
        raise ValueError("Empty lower lung lobe segment.")

    # Inferior border points
    inferior_border_z = np.array(list(column_min_z.values()))

    # Most superior point of the inferior border = diaphragmatic dome contact
    diaphragm_z = float(np.max(inferior_border_z))

    return diaphragm_z


def compute_diaphragm_plane(segmentation_node, reference_volume,
                            right_lobe_name='inferior lobe of right lung',
                            left_lobe_name='inferior lobe of left lung'):
    """
    Compute the diaphragmatic dome plane z-coordinate from both
    lower lung lobes. The more superior of the two candidates is
    selected as the final diaphragmatic dome position. Anatomically,
    the right diaphragm is pushed slightly higher than the left by
    the liver, so under normal conditions, the right lobe's dome is
    selected.

    Returns
    -------
    diaphragm_z : float
        Final diaphragmatic dome z-coordinate (RAS S, mm).
    chosen_side : str
        'right' or 'left', indicating which lobe was selected.
    """
    right_voxels, _ = get_segment_voxels_ras(
        segmentation_node, right_lobe_name, reference_volume)
    left_voxels, _ = get_segment_voxels_ras(
        segmentation_node, left_lobe_name, reference_volume)

    right_z = extract_diaphragm_z(right_voxels)
    left_z = extract_diaphragm_z(left_voxels)

    if right_z >= left_z:
        return right_z, 'right'
    else:
        return left_z, 'left'


# =============================================================================
# 3. Plane creation in Slicer
# =============================================================================

def create_axial_plane_node(name, z, color=(0.2, 0.6, 1.0), size=200.0):
    """
    Create an axial plane node in 3D Slicer at a given z-coordinate.

    Parameters
    ----------
    name : str
        Name of the plane node.
    z : float
        z-coordinate (RAS S, mm).
    color : tuple of float
        RGB color of the plane.
    size : float
        Size of the plane (mm).
    """
    if not SLICER_AVAILABLE:
        return None

    plane_node = slicer.mrmlScene.AddNewNodeByClass(
        "vtkMRMLMarkupsPlaneNode", name)
    plane_node.SetOrigin(0.0, 0.0, z)
    plane_node.SetNormal(0.0, 0.0, 1.0)
    plane_node.SetSize(size, size)

    display_node = plane_node.GetDisplayNode()
    if display_node:
        display_node.SetSelectedColor(*color)
        display_node.SetOpacity(0.3)

    return plane_node


# =============================================================================
# 4. Compartment classification and quantification
# =============================================================================

def classify_compartments(thrombus_voxels_ras, hepatic_z, diaphragm_z,
                          voxel_spacing):
    """
    Classify every thrombus voxel into one of three compartments
    (IVC / hepatic / atrium), and compute per-compartment metrics.

    Compartment definition
    ----------------------
    - IVC compartment:    z <  hepatic_z
    - hepatic compartment: hepatic_z <= z < diaphragm_z
    - atrium compartment: z >= diaphragm_z

    Parameters
    ----------
    thrombus_voxels_ras : numpy.ndarray, shape (N, 3)
        RAS coordinates of all thrombus voxels.
    hepatic_z : float
        z-coordinate (RAS S) of the hepatic vein confluence plane.
    diaphragm_z : float
        z-coordinate (RAS S) of the diaphragmatic dome plane.
    voxel_spacing : tuple of float
        Voxel spacing (x, y, z) in mm.

    Returns
    -------
    results : dict
        Per-compartment and total metrics:
        {
          'ivc':     {'voxel_count', 'volume_cc', 'length_mm',
                      'z_min', 'z_max'},
          'hepatic': {...},
          'atrium':  {...},
          'total':   {'voxel_count', 'volume_cc', 'length_mm',
                      'tip_z', 'distance_to_hepatic',
                      'distance_to_diaphragm'},
        }
    """
    z = thrombus_voxels_ras[:, 2]
    voxel_volume_cc = (voxel_spacing[0] * voxel_spacing[1]
                       * voxel_spacing[2]) / 1000.0  # mm^3 -> cm^3

    masks = {
        'ivc': z < hepatic_z,
        'hepatic': (z >= hepatic_z) & (z < diaphragm_z),
        'atrium': z >= diaphragm_z,
    }

    results = {}
    for name, mask in masks.items():
        n = int(np.sum(mask))
        if n > 0:
            zmin = float(np.min(z[mask]))
            zmax = float(np.max(z[mask]))
            length = zmax - zmin
        else:
            zmin = zmax = length = 0.0
        results[name] = {
            'voxel_count': n,
            'volume_cc': n * voxel_volume_cc,
            'length_mm': length,
            'z_min': zmin,
            'z_max': zmax,
        }

    # Total
    n_total = len(z)
    if n_total > 0:
        tip_z = float(np.max(z))
        zmin_total = float(np.min(z))
        length_total = tip_z - zmin_total
    else:
        tip_z = zmin_total = length_total = 0.0

    results['total'] = {
        'voxel_count': n_total,
        'volume_cc': n_total * voxel_volume_cc,
        'length_mm': length_total,
        'tip_z': tip_z,
        'distance_to_hepatic': tip_z - hepatic_z,
        'distance_to_diaphragm': tip_z - diaphragm_z,
    }

    return results


# =============================================================================
# 5. Right atrial invasion check
# =============================================================================

def check_ra_invasion(segmentation_node, reference_volume,
                      thrombus_segment='total_thrombus',
                      heart_segment='heart'):
    """
    Voxel-wise overlap check between the 'heart' and 'total_thrombus'
    segments.

    An overlap of zero voxels objectively excludes RA invasion.
    A non-zero overlap indicates a potential RA invasion that should
    be visually confirmed on axial slices, because the TotalSegmentator
    'heart' segment includes the whole heart without chamber-level
    subdivision.

    Returns
    -------
    overlap_voxels : int
        Number of overlapping voxels.
    """
    thrombus_voxels, _ = get_segment_voxels_ras(
        segmentation_node, thrombus_segment, reference_volume)
    heart_voxels, _ = get_segment_voxels_ras(
        segmentation_node, heart_segment, reference_volume)

    # Round to nearest mm for set comparison
    thrombus_set = set(map(tuple, np.round(thrombus_voxels).astype(int)))
    heart_set = set(map(tuple, np.round(heart_voxels).astype(int)))

    overlap = thrombus_set & heart_set
    return len(overlap)


# =============================================================================
# 6. Automated Mayo level decision
# =============================================================================

def decide_mayo_level(compartment_results, ra_overlap_voxels):
    """
    Automatically assign the Mayo level based on compartment results
    and the RA invasion check.

    Decision logic
    --------------
    - Mayo IV : atrium-compartment voxel count > 0  OR
                heart-thrombus overlap > 0
    - Mayo III: voxels exist in the hepatic compartment, but not
                Mayo IV
    - Mayo I/II: only the IVC compartment contains voxels
                (length-based criterion to be applied separately)

    Parameters
    ----------
    compartment_results : dict
        Output of classify_compartments().
    ra_overlap_voxels : int
        Output of check_ra_invasion().

    Returns
    -------
    level : str
        'I/II', 'III', or 'IV'.
    rationale : str
        Brief explanation of the decision.
    """
    atrium_n = compartment_results['atrium']['voxel_count']
    hepatic_n = compartment_results['hepatic']['voxel_count']

    if atrium_n > 0 or ra_overlap_voxels > 0:
        rationale = (
            f"Atrium-compartment voxels = {atrium_n}, "
            f"heart-thrombus overlap = {ra_overlap_voxels} voxels."
        )
        return "IV", rationale
    elif hepatic_n > 0:
        rationale = (
            f"Hepatic-compartment voxels = {hepatic_n}, "
            f"atrium = 0, RA overlap = 0."
        )
        return "III", rationale
    else:
        rationale = (
            "Only IVC compartment contains thrombus voxels. "
            "Apply length-based criterion to distinguish Mayo I vs II."
        )
        return "I/II", rationale


# =============================================================================
# 7. Main pipeline
# =============================================================================

def run_framework(segmentation_node_name='Segmentation',
                  volume_node_name='CT',
                  hepatic_vein_z=None,
                  thrombus_segment='total_thrombus',
                  heart_segment='heart',
                  right_lower_lobe_segment='inferior lobe of right lung',
                  left_lower_lobe_segment='inferior lobe of left lung',
                  create_planes=True,
                  verbose=True):
    """
    Main entry point of the framework.

    Parameters
    ----------
    segmentation_node_name : str
        Name of the vtkMRMLSegmentationNode in the Slicer scene.
    volume_node_name : str
        Name of the reference vtkMRMLScalarVolumeNode (the CT scan).
    hepatic_vein_z : float
        Manually identified z-coordinate (RAS S, mm) of the hepatic
        vein confluence plane. This value is the only manual input
        required.
    thrombus_segment : str
        Name of the manually segmented thrombus segment.
    heart_segment : str
        Name of the heart segment from TotalSegmentator.
    right_lower_lobe_segment : str
        Name of the right lower lung lobe segment from TotalSegmentator.
    left_lower_lobe_segment : str
        Name of the left lower lung lobe segment from TotalSegmentator.
    create_planes : bool
        If True, create plane nodes in the Slicer scene for visualization.
    verbose : bool
        If True, print results to the Slicer Python console.

    Returns
    -------
    summary : dict
        Full quantitative summary of the analysis.
    """
    if not SLICER_AVAILABLE:
        raise RuntimeError("This function must run inside 3D Slicer.")

    if hepatic_vein_z is None:
        raise ValueError(
            "hepatic_vein_z is required. Identify the axial slice at "
            "which the right, middle, and left hepatic veins drain into "
            "the IVC, and pass its RAS S-coordinate (mm)."
        )

    # Resolve scene nodes
    seg_node = slicer.util.getNode(segmentation_node_name)
    vol_node = slicer.util.getNode(volume_node_name)

    # Step 1: diaphragmatic dome plane
    diaphragm_z, chosen_side = compute_diaphragm_plane(
        seg_node, vol_node,
        right_lobe_name=right_lower_lobe_segment,
        left_lobe_name=left_lower_lobe_segment)

    # Step 2: thrombus voxels
    thrombus_voxels, voxel_spacing = get_segment_voxels_ras(
        seg_node, thrombus_segment, vol_node)

    # Step 3: compartment classification
    compartment_results = classify_compartments(
        thrombus_voxels, hepatic_vein_z, diaphragm_z, voxel_spacing)

    # Step 4: RA invasion check
    ra_overlap = check_ra_invasion(
        seg_node, vol_node,
        thrombus_segment=thrombus_segment,
        heart_segment=heart_segment)

    # Step 5: Mayo level decision
    mayo_level, rationale = decide_mayo_level(
        compartment_results, ra_overlap)

    # Step 6: optional plane visualization
    if create_planes:
        create_axial_plane_node(
            "Hepatic_vein_plane", hepatic_vein_z, color=(0.2, 0.6, 1.0))
        create_axial_plane_node(
            "Diaphragm_plane", diaphragm_z, color=(1.0, 0.4, 0.4))

    # Build summary
    summary = {
        'planes': {
            'hepatic_vein_z_mm': hepatic_vein_z,
            'diaphragm_z_mm': diaphragm_z,
            'diaphragm_chosen_side': chosen_side,
        },
        'voxel_spacing_mm': voxel_spacing,
        'compartments': compartment_results,
        'ra_invasion': {
            'heart_thrombus_overlap_voxels': ra_overlap,
        },
        'mayo_level': mayo_level,
        'rationale': rationale,
    }

    if verbose:
        _print_summary(summary)

    return summary


def _print_summary(s):
    """Pretty-print the result summary to the console."""
    print("=" * 70)
    print("Mayo Classification 3D Framework — Result Summary")
    print("=" * 70)

    p = s['planes']
    print(f"Hepatic vein plane (z): {p['hepatic_vein_z_mm']:+.2f} mm")
    print(f"Diaphragm plane (z):    {p['diaphragm_z_mm']:+.2f} mm "
          f"(from {p['diaphragm_chosen_side']} lower lobe)")
    print(f"Inter-plane gap:        "
          f"{p['diaphragm_z_mm'] - p['hepatic_vein_z_mm']:.2f} mm")
    print("-" * 70)

    t = s['compartments']['total']
    print(f"Total thrombus:")
    print(f"  Voxel count:   {t['voxel_count']}")
    print(f"  Volume:        {t['volume_cc']:.2f} cm^3")
    print(f"  Length:        {t['length_mm']:.2f} mm")
    print(f"  Tip z:         {t['tip_z']:+.2f} mm")
    print(f"  Tip - hepatic: {t['distance_to_hepatic']:+.2f} mm")
    print(f"  Tip - diaphr.: {t['distance_to_diaphragm']:+.2f} mm")
    print("-" * 70)

    for name in ('ivc', 'hepatic', 'atrium'):
        c = s['compartments'][name]
        print(f"{name.upper():>8s} compartment: "
              f"voxels={c['voxel_count']:>7d}  "
              f"vol={c['volume_cc']:>7.2f} cm^3  "
              f"len={c['length_mm']:>6.2f} mm")
    print("-" * 70)

    ra = s['ra_invasion']['heart_thrombus_overlap_voxels']
    print(f"RA invasion check (heart-thrombus overlap): {ra} voxels")
    print(f"==> {'Suspected RA invasion (visually verify)' if ra > 0 else 'No RA invasion detected'}")
    print("-" * 70)
    print(f"Mayo level: {s['mayo_level']}")
    print(f"Rationale:  {s['rationale']}")
    print("=" * 70)


# =============================================================================
# Entry point notice
# =============================================================================

if __name__ == '__main__':
    print(__doc__)
    print("\nTo run the framework, call run_framework(...) inside 3D Slicer.")
