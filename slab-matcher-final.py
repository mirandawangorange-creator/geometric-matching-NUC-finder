from tqdm import tqdm
from utils.generators import *
from utils.file_handling import load_slab, initialise_data
from utils.file_handling import get_saving_dir
from pymatgen.core.lattice import Lattice
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer


def slab_matcher(PCM_data, NUC_data, CONSTRAINTS=None, sample_size=None):
    if CONSTRAINTS is None:
        CONSTRAINTS = {"max_area": 330,
                       "max_mismatch": 0.01,
                       "max_angle_diff": 0.01,
                       "r1r2_tol": 0.01,
                       "tol": 100}  # Define a default tolerance
    if sample_size is None:
        sample_size = "not specified"

    match_df = pd.DataFrame(columns=["PCM_hkl",
                                     'match',
                                     'no match, adjust parameters',
                                     'r list empty, adjust SA'])

    for PCM_slab_entry in tqdm(PCM_data, desc="PCM loop", leave=True):
        loaded_PCM_slab = load_slab(PCM_slab_entry['filepath'])
        loaded_PCM_slab.lattice = Lattice(loaded_PCM_slab.lattice.matrix).get_niggli_reduced_lattice()
        df = pd.DataFrame(columns=[
            "crystal_ID",
            "area",
            "angle",
            "r1r2_tol",
            "lattice-mismatch-u",
            "lattice-mismatch-v",
            "u1v1_area",
            "u2v2_area",
            "area_ratio"
        ])
        match_tot = {"match": 0, "no match, adjust parameters": 0, "r list empty, adjust SA": 0,
                     "Singular matrix error": 0}

        for NUC_slab_entry in tqdm(NUC_data, desc=f"NUC loop for PCM index {PCM_slab_entry['miller index']}",
                                   leave=False):
            loaded_NUC_slab = load_slab(NUC_slab_entry['filepath'])
            loaded_NUC_slab.lattice = Lattice(loaded_NUC_slab.lattice.matrix).get_niggli_reduced_lattice()


            PCM_slab_alligned, NUC_slab_alligned, data_frame_entry, match = generate_aligned_lattices(
                loaded_PCM_slab,
                loaded_NUC_slab,
                max_area=CONSTRAINTS["max_area"],
                max_mismatch=CONSTRAINTS["max_mismatch"],
                max_angle_diff=CONSTRAINTS["max_angle_diff"],
                r1r2_tol=CONSTRAINTS["r1r2_tol"])

            if match == 1:  # Only process if it's a valid match
                tol = CONSTRAINTS.get("tol", 1.2)

                u1v1 = loaded_PCM_slab.lattice.matrix[:2, :2]  # Extract only the x, y components
                u2v2 = loaded_NUC_slab.lattice.matrix[:2, :2]  # Extract only the x, y components

                u1v1_area = abs(np.linalg.det(u1v1))  # Original PCM slab vector area
                u2v2_area = abs(np.linalg.det(u2v2))  # Original NUC slab vector area

                # Compute area ratio
                area_ratio = u1v1_area / u2v2_area

                if 1 / tol <= area_ratio <= tol:  # Final constraint check
                    print(f"✅ Match found within tol! Ratio: {area_ratio:.5f}")

                    # Ensure `data_frame_entry` exists before assigning values
                    if data_frame_entry is not None:
                        data_frame_entry[
                            "crystal_ID"] = f"{NUC_slab_entry['crystal_ID']}-{NUC_slab_entry['miller index']}"  # Ensure proper ID
                        data_frame_entry["u1v1_area"] = u1v1_area
                        data_frame_entry["u2v2_area"] = u2v2_area
                        data_frame_entry["area_ratio"] = area_ratio

                        # Append the valid entry to the dataframe
                        df = pd.concat([df, pd.DataFrame([data_frame_entry])], ignore_index=True)

                    match_tot["match"] += 1

                else:
                    print(f"❌ Out of bounds! Ratio: {area_ratio:.5f} (should be between {1 / tol:.5f} and {tol:.5f})")

            elif match == 0:
                match_tot['no match, adjust parameters'] += 1
            elif match == 2:
                match_tot["r list empty, adjust SA"] += 1
            else:
                match_tot['Singular matrix error'] += 1

        match_tot['PCM_hkl'] = PCM_slab_entry['miller index']
        match_df = pd.concat([match_df, pd.DataFrame([match_tot])], ignore_index=True)
        print(match_df)

        PCM_name = PCM_slab_entry['crystal_ID'].split('-')[0]
        saving_dir = get_saving_dir(
            f"{PCM_name}-max_area={CONSTRAINTS['max_area']}-max_mismatch={CONSTRAINTS['max_mismatch']}-max_angle_diff={CONSTRAINTS['max_angle_diff']}-r1r2_tol={CONSTRAINTS['r1r2_tol']}-tol={CONSTRAINTS['tol']}")

        df.to_csv(
            f"{saving_dir}/matched_vectors-{PCM_name}-{PCM_slab_entry['miller index']}.csv",
            index=False)

    match_df.to_csv(f"{saving_dir}/hits.csv")
    return


if __name__ == '__main__':
    sample_size = 1
    start_at_pcm_row = 0
    WORKING_DIR = "Preprocessing_dirs/magnesium nitrate environment/batch_2"

    PCM_data, NUC_data = initialise_data(sample_size, WORKING_DIR, start_at_pcm_row)
    constraints = {"max_area": 730,
                   "max_mismatch": 0.02,
                   "max_angle_diff": 0.01,
                   "r1r2_tol": 0.02,
                   "tol": 5.0}
    slab_matcher(PCM_data, NUC_data, constraints, sample_size)
