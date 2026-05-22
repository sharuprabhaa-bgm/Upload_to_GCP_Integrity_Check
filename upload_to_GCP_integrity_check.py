# -*- coding: utf-8 -*-
"""
Created on Aug 22 2025
@author: Naavarasi

Updated by @Sharu on 07-Mar-26
This script performs the following tasks:
1. Prepares lists of FASTQ files and other files for upload.
2. Uploads FASTQ files to a specified GCP bucket Folder.
3. Uploads other files to a different folder maintaining directory structure.
4. Validates the integrity of uploaded FASTQ files by comparing local and GCP MD5 checksums and read counts.
5. Logs the validation results in a CSV file and uploads it to the FASTQ bucket.
"""

import os
import sys
import shutil
import subprocess
import gzip
import hashlib
import csv
import base64 
import binascii

# ---------------- CONFIGURATION ----------------
MONTH = "March_26"
FOLDER = "07_March_26_UV491"

FASTQ_FOLDER = "FASTQ"

FASTQ_BUCKET = f"gs://fbc-bucket-prod-blrmgisd-asst1/Batchwise_FASTQs/{MONTH}/{FOLDER}_FASTQs" # change path for different bucket
ALL_FILES_BUCKET = f"gs://fbc-bucket-prod-blrmgisd-asst1/Batchwise_Downstream_Backup/{MONTH}/{FOLDER}_Analysis" #change path for different bucket

BASE_LOCAL_DIR = "./"

LOG_CSV = f"{FOLDER}_fastq_integrity_log.csv"
# ------------------------------------------------


# ---------------- INTEGRITY FUNCTIONS ----------------

def calculate_md5(file_path):
    hash_md5 = hashlib.md5()
    with open(file_path, "rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            hash_md5.update(chunk)
    return hash_md5.hexdigest()


def count_reads_fastq(file_path):
    lines = 0
    with gzip.open(file_path, "rt") as f:
        for _ in f:
            lines += 1
    return lines // 4


def get_gcp_md5(gcp_path):
    try:
        result = subprocess.check_output(
            f"gsutil stat {gcp_path}", shell=True, text=True
        )
        for line in result.splitlines():
            if "Hash (md5)" in line:
                md5_base64 = line.split(":")[1].strip()

                # CONVERT BASE64 → HEX
                md5_bytes = base64.b64decode(md5_base64)
                md5_hex = binascii.hexlify(md5_bytes).decode()

                return md5_hex
    except:
        return None


def count_reads_gcp(gcp_path):
    try:
        cmd = f'gsutil cat "{gcp_path}" | gzip -dc | awk \'END {{print NR/4}}\''
        reads = subprocess.check_output(cmd, shell=True, text=True).strip()
        return int(float(reads))
    except:
        return None


def log_to_csv(rows):
    file_exists = os.path.isfile(LOG_CSV)

    with open(LOG_CSV, "a", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        if not file_exists:
            writer.writeheader()
        writer.writerows(rows)

# ------------------------------------------------------


def prepare_lists():
    fastq_list = []
    other_list = []

    os.makedirs(FASTQ_FOLDER, exist_ok=True)

    renaming_script_src = "/home/bioinfo/Programs/NGS3Pipeline/Abs_Indigene/Renaming-Downstream.py"
    renaming_script_dst = os.path.join(FASTQ_FOLDER, "Renaming-Downstream.py")

    try:
        shutil.copy2(renaming_script_src, renaming_script_dst)
    except Exception as e:
        print(f"Warning: Could not copy renaming script: {e}")

    before_rename = []
    for root, _, files in os.walk(BASE_LOCAL_DIR):
        for file in files:
            file_path = os.path.join(root, file)

            if os.path.abspath(FASTQ_FOLDER) in os.path.abspath(file_path):
                continue

            if file.endswith(".fastq.gz"):
                dest_path = os.path.join(FASTQ_FOLDER, file)
                shutil.move(file_path, dest_path)
                before_rename.append(file)
            else:
                other_list.append(os.path.abspath(file_path))

    print("\nRunning Renaming_Downstream.py on FASTQs...")
    ret = subprocess.run(["python3", "Renaming-Downstream.py"], cwd=FASTQ_FOLDER)

    if ret != 0:
        print("Warning: Renaming script failed.")

    after_rename = [f for f in os.listdir(FASTQ_FOLDER) if f.endswith(".fastq.gz")]

    # --- Track renamed vs not renamed ---
    renamed = set(after_rename) - set(before_rename)
    not_renamed = set(before_rename) & set(after_rename)

    if renamed:
        print("\n✅ Renamed samples:")
        for f in sorted(renamed):
            print(f" - {f}")

    if not_renamed:
        print("\n⚠️  Not renamed (kept original names or no matching pattern):")
        for f in sorted(not_renamed):
            print(f" - {f}")

    fastq_list = [os.path.abspath(os.path.join(FASTQ_FOLDER, f)) for f in after_rename]

    with open("fastq_list.txt", "w") as f:
        f.write("\n".join(fastq_list))

    with open("all_files_list.txt", "w") as f:
        f.write("\n".join(other_list))

    print(f"\nPrepared file lists:")
    print(f" - FASTQ files (post-renaming): {len(fastq_list)}, saved in fastq_list.txt")
    print(f" - Other files: {len(other_list)}, saved in all_files_list.txt")

    return fastq_list, "all_files_list.txt"



# ---------------- FASTQ UPLOAD ----------------

def upload_fastqs(fastq_list):
    print("\n--- Uploading ALL FASTQs ---")

    for local_path in fastq_list:
        file_name = os.path.basename(local_path)

        print(f"Uploading {file_name}")
        cmd = f'gsutil -m cp -r "{local_path}" "{FASTQ_BUCKET}/"'
        ret = os.system(cmd)

        if ret != 0:
            print(f"Error uploading {file_name}")
        else:
            print(f"Uploaded successfully {file_name}")

# ---------------- BULK VALIDATION ----------------

def bulk_validate_fastqs(fastq_list):
    print("\n--- Bulk FASTQ Integrity Validation (R1/R2 Paired) ---")

    rows = []

    # Group FASTQs by sample
    sample_dict = {}

    for path in fastq_list:
        file_name = os.path.basename(path)
        sample_id = file_name.split("_")[0]

        if sample_id not in sample_dict:
            sample_dict[sample_id] = {}

        if "_R1" in file_name:
            sample_dict[sample_id]["R1"] = path
        elif "_R2" in file_name:
            sample_dict[sample_id]["R2"] = path

    # Validate per sample
    for sample_id, reads in sample_dict.items():

        print(f"\nValidating Sample: {sample_id}")

        r1_local = reads.get("R1")
        r2_local = reads.get("R2")

        r1_name = os.path.basename(r1_local) if r1_local else None
        r2_name = os.path.basename(r2_local) if r2_local else None

        r1_gcp = f"{FASTQ_BUCKET}/{r1_name}" if r1_name else None
        r2_gcp = f"{FASTQ_BUCKET}/{r2_name}" if r2_name else None

        # ---- R1 ----
        md5_local_r1 = calculate_md5(r1_local) if r1_local else None
        reads_local_r1 = count_reads_fastq(r1_local) if r1_local else None

        md5_gcp_r1 = get_gcp_md5(r1_gcp) if r1_gcp else None
        reads_gcp_r1 = count_reads_gcp(r1_gcp) if r1_gcp else None

        r1_match = (md5_local_r1 == md5_gcp_r1) and (reads_local_r1 == reads_gcp_r1)

        # ---- R2 ----
        md5_local_r2 = calculate_md5(r2_local) if r2_local else None
        reads_local_r2 = count_reads_fastq(r2_local) if r2_local else None

        md5_gcp_r2 = get_gcp_md5(r2_gcp) if r2_gcp else None
        reads_gcp_r2 = count_reads_gcp(r2_gcp) if r2_gcp else None

        r2_match = (md5_local_r2 == md5_gcp_r2) and (reads_local_r2 == reads_gcp_r2)

        # ---- Final Status ----
        if r1_match and r2_match:
            status = "MATCH"
            print("Sample MATCH ✅ (R1 & R2)")
        else:
            status = "CORRUPTED"
            print("Sample CORRUPTED ❌")

        rows.append({
            "sample_ID": sample_id,

            "R1_file": r1_name,
            "md5_local_R1": md5_local_r1,
            "reads_local_R1": reads_local_r1,
            "md5_gcp_R1": md5_gcp_r1,
            "reads_gcp_R1": reads_gcp_r1,
            "R1_status": "MATCH" if r1_match else "FAIL",

            "R2_file": r2_name,
            "md5_local_R2": md5_local_r2,
            "reads_local_R2": reads_local_r2,
            "md5_gcp_R2": md5_gcp_r2,
            "reads_gcp_R2": reads_gcp_r2,
            "R2_status": "MATCH" if r2_match else "FAIL",

            "final_status": status
        })

    log_to_csv(rows)

    print(f"\nCSV log saved → {LOG_CSV}")

#.............Integrity Log upload to GCP.............
    print("\nUploading integrity CSV to FASTQ bucket...")
    cmd = f'gsutil cp "{LOG_CSV}" "{FASTQ_BUCKET}/"'
    os.system(cmd)

# ---------------- DOWNSTREAM UPLOAD ----------------

def upload_all_files(file_list):
    print("\n--- Uploading Downstream Files ---")

    with open(file_list, "r") as f:
        file_paths = [line.strip() for line in f if line.strip()]

    for abs_local_path in file_paths:
        relative_path = os.path.relpath(abs_local_path, BASE_LOCAL_DIR)
        gcp_path = f"{ALL_FILES_BUCKET}/{relative_path.replace(os.sep, '/')}"
        cmd = f'gsutil -m cp -r "{abs_local_path}" "{gcp_path}"'
        ret = os.system(cmd)

        if ret != 0:
            print(f"Error uploading {abs_local_path}")
        else:
            print(f"Uploaded {abs_local_path} successfully.")


# ---------------- MAIN ----------------

if __name__ == "__main__":
    fastq_list, all_files_list_file = prepare_lists()

    print("\nThis script will:")
    print(f" 1. Upload FASTQs from fastq_list.txt -> {FASTQ_BUCKET}")
    print(f" 2. Upload other files from all_files_list.txt -> {ALL_FILES_BUCKET}")
    confirm = input("\nProceed with upload? (YES/NO): ")

    if confirm.strip().upper() != "YES":
        print("Upload cancelled by user")
        sys.exit(0)

    upload_fastqs(fastq_list)
    bulk_validate_fastqs(fastq_list)
    upload_all_files(all_files_list_file)


    print("\nAll uploads complete ✅")

"""
# For integrity validation only (skip uploads)

if __name__ == "__main__":

    # ✅ Read already prepared FASTQ list
    with open("fastq_list.txt", "r") as f:
        fastq_list = [line.strip() for line in f if line.strip()]

    print("\nRunning FASTQ Integrity Validation ONLY")
    print(f"Total FASTQs: {len(fastq_list)}")

    bulk_validate_fastqs(fastq_list)

    print("\nValidation complete ✅")
"""
