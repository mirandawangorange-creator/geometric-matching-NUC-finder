from utils.preprocessing import *



def attempt_transfer(PCM_bounds, dictionary_of_nuc, working_dir, PCM, sift_arg=False):
    hit_count = 0
    miss_count = 0
    fail_count = 0
    unparseable_files = []
    nuc_vols = []
    for entry in dictionary_of_nuc:
        try:
            atoms = ase_read(f"{working_dir}/{PCM} nucleators/{entry['filepath']}")
            size = Atoms.get_volume(atoms)
            print(size)

            # 0.6*volume of PCM < volume of nucleator < 1.5*volume of PCM
            # print(entry)
            # nuc_vols.append({entry['NUC_ID']: size})
            if not sift_arg:
                # atoms.write(f'{working_dir}/transferred/{entry["NUC_ID"]}-{entry["quality"]}.cif')
                atoms.write(f'{working_dir}/transferred/{entry["filepath"]}')
                hit_count += 1
            else:
                if PCM_bounds['lower_bound'] < size < PCM_bounds['upper_bound']:
                    atoms.write(f'{working_dir}/transferred/{entry["filepath"]}')
                    hit_count += 1
                else:
                    miss_count += 1

        except:
            unparseable_files.append(entry['filepath'])
            # print(f"failed {entry['filepath']}")
            fail_count += 1

    print(f"\n\n{hit_count} nucleators were found to have the right volume\n \
            {miss_count} nucleators didnt have the right volume\n \
            {fail_count} nucleators failed to parse\n \
            of {len(dictionary_of_nuc)} potential nucleators")
    return unparseable_files, nuc_vols


import concurrent.futures
import os
import time
import pandas as pd

# Timeout for each get_miller_slabs task (5 minutes = 300 seconds)
TASK_TIMEOUT = 300  # You can change this value as needed


def process_get_miller_slabs(entry, transferred_cwd, NUC_slab_folder_name):
    """
    Process each get_miller_slabs task and apply a timeout.
    """
    try:
        # Call the get_miller_slabs function for each entry in transferred_list
        NUC_dict = get_miller_slabs([entry], transferred_cwd, NUC_slab_folder_name)

        # Return the result if processing is successful
        return NUC_dict

    except Exception as e:
        # If any error occurs, log it and return None
        print(f"Error processing {entry}: {e}")
        return None


def attempt_get_miller_slabs_with_timeout(transferred_list, transferred_cwd, NUC_slab_folder_name):
    """
    Attempt to process get_miller_slabs with a timeout for each task.
    If a task takes longer than the timeout, remove the data point and clean up.
    """
    NUC_dict = {}
    failed_entries = []

    with concurrent.futures.ThreadPoolExecutor() as executor:
        futures = {executor.submit(process_get_miller_slabs, entry, transferred_cwd, NUC_slab_folder_name): entry for
                   entry in transferred_list}

        for future in concurrent.futures.as_completed(futures):
            entry = futures[future]
            try:
                result = future.result(timeout=TASK_TIMEOUT)
                if result:
                    NUC_dict[entry] = result
                else:
                    failed_entries.append(entry)
                    # Clean up: Delete the file or folder related to the failed entry
                    print(f"Cleaning up {entry} due to timeout")
                    folder_to_delete = f"{transferred_cwd}/{entry}"
                    if os.path.exists(folder_to_delete):
                        os.rmdir(folder_to_delete)  # Or use shutil.rmtree for non-empty directories
            except concurrent.futures.TimeoutError:
                # Handle timeout: log and delete the data point
                print(f"Timeout exceeded for {entry}. Removing data point.")
                failed_entries.append(entry)
                folder_to_delete = f"{transferred_cwd}/{entry}"
                if os.path.exists(folder_to_delete):
                    os.rmdir(folder_to_delete)
            except Exception as e:
                print(f"Error processing {entry}: {e}")
                failed_entries.append(entry)

    return NUC_dict, failed_entries


import concurrent.futures
import os
import time
import pandas as pd

# Timeout for each get_miller_slabs task (5 minutes = 300 seconds)
TASK_TIMEOUT = 300  # You can change this value as needed


def process_get_miller_slabs(entry, transferred_cwd, NUC_slab_folder_name):
    """
    Process each get_miller_slabs task and apply a timeout.
    """
    try:
        # Call the get_miller_slabs function for each entry in transferred_list
        NUC_dict = get_miller_slabs([entry], transferred_cwd, NUC_slab_folder_name)

        # Return the result if processing is successful
        return NUC_dict

    except Exception as e:
        # If any error occurs, log it and return None
        print(f"Error processing {entry}: {e}")
        return None


def attempt_get_miller_slabs_with_timeout(transferred_list, transferred_cwd, NUC_slab_folder_name):
    """
    Attempt to process get_miller_slabs with a timeout for each task.
    If a task takes longer than the timeout, remove the data point and clean up.
    """
    NUC_dict = {}
    failed_entries = []

    with concurrent.futures.ThreadPoolExecutor() as executor:
        futures = {executor.submit(process_get_miller_slabs, entry, transferred_cwd, NUC_slab_folder_name): entry for
                   entry in transferred_list}

        for future in concurrent.futures.as_completed(futures):
            entry = futures[future]
            try:
                result = future.result(timeout=TASK_TIMEOUT)
                if result:
                    NUC_dict[entry] = result
                else:
                    failed_entries.append(entry)
                    # Clean up: Delete the file or folder related to the failed entry
                    print(f"Cleaning up {entry} due to timeout")
                    folder_to_delete = f"{transferred_cwd}/{entry}"
                    if os.path.exists(folder_to_delete):
                        os.rmdir(folder_to_delete)  # Or use shutil.rmtree for non-empty directories
            except concurrent.futures.TimeoutError:
                # Handle timeout: log and delete the data point
                print(f"Timeout exceeded for {entry}. Removing data point.")
                failed_entries.append(entry)
                folder_to_delete = f"{transferred_cwd}/{entry}"
                if os.path.exists(folder_to_delete):
                    os.rmdir(folder_to_delete)
            except Exception as e:
                print(f"Error processing {entry}: {e}")
                failed_entries.append(entry)

    return NUC_dict, failed_entries


if __name__ == "__main__":
    # CONSTANTS
    PCM_IN_QUESTION_ROOT = "magnesium chloride environment"
    PCM_IN_QUESTION = "MgCl26H2O"
    PCM_FILENAME = "MgCl26H2O.cif"

    PCM_WORKING_DIR = f"Preprocessing_dirs/{PCM_IN_QUESTION_ROOT}"

    # BEGIN PROGRAM
    PCM_filepath = f"{PCM_WORKING_DIR}/{PCM_IN_QUESTION}/{PCM_FILENAME}"
    NUC_dir = f"{PCM_WORKING_DIR}/{PCM_IN_QUESTION} nucleators"
    bounds = get_pcm_volume(PCM_filepath) #get_pcm_volume in processing.py
    print(bounds)

    nuc_files, pcm_file = initiate_file_structure(NUC_dir, PCM_filepath)

    unparseable_files, nuc_vols = attempt_transfer(bounds, nuc_files, PCM_WORKING_DIR, PCM_IN_QUESTION, sift_arg=True)
    print(nuc_vols)
    # print("\nTHE FOLLOWING FILES FAILED TO PARSE")
    # for i in unparseable_files:
        # print(f"{i}")

    # FILE MANAGEMENT INITIATION
    NUC_folder_name = f"transferred"
    NUC_slab_folder_name = f"{PCM_WORKING_DIR}/NUC_slabs"
    PCM_folder_name = f"{PCM_WORKING_DIR}/{PCM_IN_QUESTION}"
    PCM_slab_folder_name = f"{PCM_WORKING_DIR}/PCM_slabs"

    transferred_cwd = f"{PCM_WORKING_DIR}/{NUC_folder_name}"
    transferred_list = os.listdir(transferred_cwd)
    spec_PCM_list = [PCM_FILENAME]

    NUC_dict = get_miller_slabs(transferred_list, transferred_cwd, NUC_slab_folder_name) #get_miller_slabs in processing.py
    (pd.DataFrame(NUC_dict)).to_csv(f"{NUC_slab_folder_name}/dictionary_data.csv", index=False)
    PCM_dict = get_miller_slabs(spec_PCM_list, PCM_folder_name, PCM_slab_folder_name)
    (pd.DataFrame(PCM_dict)).to_csv(f"{PCM_slab_folder_name}/dictionary_data.csv", index=False)












