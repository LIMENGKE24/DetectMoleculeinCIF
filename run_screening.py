import os
import shutil
import logging
import glob
from tqdm import tqdm
from collections import Counter
from molecule_detector import find_molecules_in_cif

# ==========================================
#              USER SETTINGS
# ==========================================

# 1. Directory to screen (can be absolute or relative path)
INPUT_DIR = "./examples"  

# 2. Molecules to search for
# Options: "CO2", "H2", "O2", "NH3", "CH4"
# The script will copy files that contain AT LEAST one of these.
TARGET_MOLECULES = ["CO2", "NH3", "CH4", "H2", "O2"]

# 3. Output directory for hits
OUTPUT_DIR = "found_molecules"

# 4. Log file name
LOG_FILE = "screening_results.log"
SUMMARY_FILE = "screening_summary.log"

# 5. Angle tolerance for geometry checks (degrees)
ANGLE_TOLERANCE = 15

# ==========================================
#           END OF SETTINGS
# ==========================================

def setup_logging(log_file):
    logging.basicConfig(
        filename=log_file,
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        filemode='w' # Overwrite log file each run
    )
    console = logging.StreamHandler()
    console.setLevel(logging.WARNING) # Only warning/error to console to keep progress bar clean
    logging.getLogger('').addHandler(console)

def main():
    # Setup
    setup_logging(LOG_FILE)
    
    if not os.path.exists(OUTPUT_DIR):
        os.makedirs(OUTPUT_DIR)
        logging.info(f"Created output directory: {OUTPUT_DIR}")
    
    # Get List of CIF files
    cif_files = glob.glob(os.path.join(INPUT_DIR, "*.cif"))
    
    if not cif_files:
        print(f"No .cif files found in {INPUT_DIR}")
        return

    print(f"Starting screening of {len(cif_files)} files...")
    logging.info(f"Started screening. Settings: Targets={TARGET_MOLECULES}, Input={INPUT_DIR}, AngleTol={ANGLE_TOLERANCE}")

    # Statistics
    total_files = len(cif_files)
    processed_count = 0
    match_count = 0
    error_count = 0
    
    found_stats = Counter()

    # Progress Bar Loop
    pbar = tqdm(cif_files, desc="Processing", unit="file")
    
    for cif_path in pbar:
        filename = os.path.basename(cif_path)
        processed_count += 1
        
        try:
            # Run detection using the module
            molecules = find_molecules_in_cif(cif_path, angle_tol=ANGLE_TOLERANCE)
            
            # Filter for targets
            found_types = [m['type'] for m in molecules]
            
            # Check if any detected molecule matches our targets
            hits = [t for t in found_types if t in TARGET_MOLECULES]
            
            if hits:
                match_count += 1
                unique_hits = set(hits)
                found_stats.update(unique_hits)
                
                # Copy file
                dest_path = os.path.join(OUTPUT_DIR, filename)
                shutil.copy2(cif_path, dest_path)
                
                # Log success
                logging.info(f"HIT: {filename} -> Found: {dict(Counter(hits))}")
                
                # Update progress bar postfix to show matches in real-time
                pbar.set_postfix({"Matches": match_count})
            else:
                logging.info(f"MISS: {filename} -> Found: {dict(Counter(found_types)) if found_types else 'None'}")

        except Exception as e:
            error_count += 1
            logging.error(f"ERROR: Failed to process {filename}: {str(e)}")
            pbar.write(f"Error processing {filename}: {e}")

    # Summary
    summary_text = []
    summary_text.append("\n" + "="*40)
    summary_text.append("           SCREENING SUMMARY")
    summary_text.append("="*40)
    summary_text.append(f"Total Files Processed : {processed_count}")
    summary_text.append(f"Files with Matches    : {match_count}")
    summary_text.append(f"Errors                : {error_count}")
    summary_text.append("-" * 40)
    summary_text.append("Breakdown of Findings (Files containing):")
    for mol, count in found_stats.items():
        summary_text.append(f"  - {mol:<5}: {count}")
    summary_text.append("-" * 40)
    summary_text.append(f"Matching files copied to: {os.path.abspath(OUTPUT_DIR)}")
    summary_text.append(f"Detailed log saved to   : {os.path.abspath(LOG_FILE)}")
    summary_text.append("="*40)
    
    final_output = "\n".join(summary_text)
    print(final_output)
    
    # Save summary to file
    with open(SUMMARY_FILE, "w") as f:
        f.write(final_output)
    print(f"Summary log saved to    : {os.path.abspath(SUMMARY_FILE)}")

if __name__ == "__main__":
    main()
