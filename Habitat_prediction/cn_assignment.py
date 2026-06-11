
# Construct supervised habitat labels from CN assignment scores.
# Low-cellularity patches are assigned to class 0 (background/other).
# High-cellularity patches are assigned to the most probable CN class only when
# the assignment confidence is >= 0.6. Intermediate or ambiguous patches are
# excluded using the same rule for both training and validation.
import os
from os.path import join
import pandas as pd
import numpy as np
from pathlib import Path
import tqdm


data_dir="/path/to/label_csvs"

# Get patient-level label CSV files.
# Expected input format: one CSV per patient/sample named "<patient_id>_labels.csv".
# Exclude generated split files to avoid accidentally reusing train/validation outputs.
csv_files = sorted([
    p for p in Path(data_dir).glob('*_labels.csv')
    if p.name not in {'train_labels.csv', 'val_labels.csv'}
])

if len(csv_files) == 0:
    raise FileNotFoundError(
        f"No patient-level '*_labels.csv' files found in data_dir: {Path(data_dir).resolve()}"
    )

# Derive patient IDs from filenames without truncating IDs that contain underscores.
patient_ids = sorted({p.stem[:-len('_labels')] for p in csv_files})

if len(patient_ids) < 2:
    raise ValueError("At least two patients/samples are required for an 80/20 train-validation split.")


# Randomly split patient IDs into training and validation sets.
np.random.seed(5)
np.random.shuffle(patient_ids)
train_ids = patient_ids[:int(len(patient_ids)*0.8)]
val_ids = patient_ids[int(len(patient_ids)*0.8):]

assert set(train_ids).isdisjoint(set(val_ids)), "Patient overlap between train and validation sets."

train_csvs=[]
for train_id in train_ids:
    train_csv=pd.read_csv(join(data_dir,f'{train_id}_labels.csv'))
    train_csv['image_path'] = train_csv['image_name'].apply(lambda x: join(data_dir,train_id,x))
    train_csvs.append(train_csv)
train_csvs=pd.concat(train_csvs)
val_csvs=[]
for val_id in val_ids:
    val_csv=pd.read_csv(join(data_dir,f'{val_id}_labels.csv'))
    val_csv['image_path'] = val_csv['image_name'].apply(lambda x: join(data_dir,val_id,x))
    val_csvs.append(val_csv)
val_csvs=pd.concat(val_csvs)
label_columns = [f'label_{i}' for i in range(1, 11)]
#get cell_count <=5
train_csvs_others = train_csvs[train_csvs['cell_count'] <= 5].copy()
train_csvs_others['label'] = 0
#get cell_count >15
train_csvs = train_csvs[train_csvs['cell_count'] > 15].copy()
train_csvs = train_csvs[train_csvs[label_columns].max(axis=1) >= 0.6]
#get labels of each row using the maximum value of label columns
train_csvs['label'] = train_csvs[label_columns].idxmax(axis=1).apply(lambda x: int(x.split('_')[1]))
train_csvs['label'] = train_csvs['label'].astype(int)
train_csvs = pd.concat([train_csvs, train_csvs_others])
train_csvs.reset_index(drop=True, inplace=True)

#get validation csvs
val_csvs_others = val_csvs[val_csvs['cell_count'] <= 5].copy()
val_csvs_others['label'] = 0
#get cell_count >15
val_csvs = val_csvs[val_csvs['cell_count'] > 15].copy()
val_csvs = val_csvs[val_csvs[label_columns].max(axis=1) >= 0.6]
val_csvs['label'] = val_csvs[label_columns].idxmax(axis=1).apply(lambda x: int(x.split('_')[1]))
val_csvs['label'] = val_csvs['label'].astype(int)
val_csvs = pd.concat([val_csvs, val_csvs_others])
val_csvs.reset_index(drop=True, inplace=True)

#save train and validation csvs
train_csvs.to_csv(join(data_dir, 'train_labels.csv'), index=False)
val_csvs.to_csv(join(data_dir, 'val_labels.csv'), index=False)
