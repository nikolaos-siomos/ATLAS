# ATLAS GUI

The ATLAS GUI edits the three INI files and runs ATLAS. This guide covers installation, the everyday workflow, and the controls in the editor and Run tab.

The blue circular **i** buttons open help. The **GUI-doc** button opens this guide online in your default browser.

## 1. Install and start the GUI

The GUI is installed with ATLAS. Activate the environment where ATLAS is installed, then run:

    atlas-gui

For an editable development checkout, run these commands from the repository root:

    python -m pip install -e ".[dev]"
    atlas-gui

Other supported launch forms are:

    python -m atlas_actris.GUI
    python src/atlas_actris/GUI/atlas_schema_gui.py

The direct-file form is intended for development. For normal use, prefer `atlas-gui`.

The GUI supports Python 3.9–3.13 on Windows, Linux and macOS. Tkinter must be installed in the same Python environment. To check it, run:

    python -m tkinter

A small test window should appear. On Debian/Ubuntu, install `python3-tk` if Tkinter is missing. A desktop display is required.

## 2. Choose your INI folder

When the GUI opens, it does not show a folder chooser automatically and does not reopen the last INI files. Click **Choose INI folder ...** when you are ready, then select the folder containing your files.

![Schematic view of the INI folder chooser](atlas_gui_images/folder_browser.svg)

The chooser shows folders and files in a list. INI files are visible so you can check which files are present, but you must select a folder.

1. Navigate with **Up**, **Home**, **Refresh**, or the **Location** field and **Go**.
2. Double-click a folder to open it.
3. To include hidden files, tick **Show hidden files**. It applies only to that chooser.
4. Select the working folder and click **Select folder**.

The GUI loads `call_atlas.ini` and follows its configuration and settings paths. Missing standard files are prepared as empty drafts; existing files are not overwritten. Empty settings use ATLAS defaults. A loading window appears while files are read.

The last folder is remembered only as the starting location for a later browse. It is not reopened automatically.

### How the INI files are found

The selected `call_atlas.ini` can point to the other files:

| Entry in `call_atlas.ini` | If supplied | If empty |
| --- | --- | --- |
| `atlas_configuration_file` | The referenced configuration file | `config_file.ini` beside `call_atlas.ini` |
| `atlas_settings_file` | The referenced settings file | `settings_file.ini` beside `call_atlas.ini` |

Relative paths are resolved from the folder containing `call_atlas.ini`. If a supplied configuration path is missing or invalid, the GUI warns you and opens an empty editable draft. It does not silently choose a different file. Missing settings can be created as an empty file; ATLAS supplies their defaults.

You can also choose another folder later with **Choose INI folder ...**. Save or discard unsaved edits first. The Run-tab **Browse ...** button selects `call_atlas.ini` and loads its associated INI files into the editor tabs.

## 3. Edit and save INI files

![Schematic view of the INI editor](atlas_gui_images/editor_overview.svg)

Each top-level tab edits one file: `call_atlas.ini`, `config_file.ini` or `settings_file.ini`. The section tabs inside each editor show groups of parameters.

### Everyday editing steps

1. Open the tab for the file you want to edit.
2. Find the parameter and enter a value. The default shown under a field is a guide; it is not added to the file unless you enter it.
3. Click the blue **i** beside a parameter to see its description, default, allowed values and other help.
4. Click **Check ini-file entries** to check required values, types, ranges, choices and list lengths.
5. Click **Save** or **Save as ...**.

Use **Open ...** to load one INI file on its own. Choose an INI folder or use the Run-tab browser when you want the editor tabs to load together.

Fields with a **Browse** button can be selected through a file or folder dialog. In `call_atlas.ini` → `explicit_folders`, choose the folder; the INI entry stores its folder name.

### Dropdowns for list fields

Some list fields have a dropdown with allowed values. Click a value to add it to the current list, separated by a comma. You can also type into these dropdowns, edit existing values, or delete characters. In `config_file.ini` → **Channels**, repeated values are kept: select the same code again for each channel that uses it. Other dropdown lists avoid adding a duplicate.

- In `call_atlas.ini`, this applies to `process`, `process_qck`, `process_bgd` and the list fields in `filter_channels` except `select_channels` and `exclude_wavelength(s)`.
- In `config_file.ini` → **Channels**, this applies to `telescope_type`, `channel_type`, `acquisition_mode` and `channel_subtype`.
- In `settings_file.ini`, this applies to `exclude_channel_subtype`, `exclude_acquisition_mode`, `exclude_channel_type` and `exclude_telescope_type`, except in `polarisation_calibration`.

### Show existing channels

Click **Show existing channels** in any of the three INI tabs. The window uses the current values from `config_file.ini` → **Channels**, including unsaved edits. It combines `detected_wavelength`, `telescope_type`, `channel_type`, `acquisition_mode` and `channel_subtype` in that order. The wavelength is rounded and written as four digits at the start of the ID.

Each ID is followed by short explanations for its four code letters. For example:

    1064npaw: telescope_type: n - first near range telescope; channel_type: p - co-polar; acquisition_mode: a - analog channels; channel_subtype: w - H2O Raman line.

The values for each channel must be in the same position across all five fields. Incomplete or invalid entries are skipped, and the window shows how many were skipped.

### Filters and help

The three checkboxes above the section tabs work as filters and save options:

- **Show recommended inputs** displays recommended fields.
- **Show optional inputs** displays optional fields.
- **Include parameter descriptions on save** adds descriptions to the saved INI. It is off by default.

A single blue **i** beside these three controls explains all three. Hiding fields does not delete their values; hidden values are still saved.

### Saving behavior

- Only fields with supplied values are written. Empty fields use ATLAS defaults.
- Values such as `False` and `0` are saved when entered.
- The GUI trims leading and trailing spaces in values.
- By default, files are saved as compact INI files without parameter descriptions. Tick **Include parameter descriptions on save** to include them.
- Saving regenerates the file, so the original comments and spacing may change.
- If a file was changed outside the GUI, the GUI protects it from accidental overwrite.

If you change the configuration or settings path in `call_atlas.ini`, select that INI again in the Run tab to reload the linked files.

## 4. Run ATLAS

![Schematic view of the Run tab](atlas_gui_images/run_tab.svg)

1. Check that the Run tab shows the `call_atlas.ini` you want to use. Use **Browse ...** to select a different file.
2. Save edited INI files. The GUI will stop you from starting with unsaved edits.
3. Choose any actions in **After processing**, then click **Start**.
4. Follow progress and messages in the output area. Click **Stop** to stop a running process.

The GUI runs the ATLAS installation in its own Python environment. That environment is shown in the Run tab; it is not selected there. To use a different environment, activate it in a terminal and start `atlas-gui` from that environment.

### Actions after processing

The adjacent blue **i** buttons open help for the cache and stage controls.

| Control | What it does |
| --- | --- |
| **Clean cached files** | Unchecked by default. Removes reusable lidar-data caches after processing succeeds. The next run may take longer while caches are rebuilt. |
| **Default** | Keeps existing exported stage files and exports no new stages. |
| **Clean stages** | Deletes exported stage files in the current output folder after processing succeeds. They must be exported again if needed. |
| **Export stages** | Exports the stages selected in `call_atlas.ini`. Set the selection there under `export_stages` or `export_all`. Existing exports with the same names are replaced. |

The cache checkbox is applied after a successful run. It does not clear a cache before the current run starts. The stage help text says “Clean stage”; the dropdown option is labelled “Clean stages”.

## 5. Help and troubleshooting

- Click **GUI-doc** to open the online [ATLAS GUI guide](https://nikolaos-siomos.github.io/ATLAS/atlas_gui) in your default browser.
- If the GUI cannot open, check that Tkinter is installed in the active Python environment and that a desktop display is available.
- On Linux, `atlas-gui` bypasses the desktop input-method connection by default because it can slow down Tk or disrupt keyboard input. To use the system input method, run:

      atlas-gui --system-input-method

  This affects only the GUI process.
- If text looks rough on Linux, run:

      atlas-gui --font-info

  The diagnostic reports Tk and font information without opening the editor or changing system settings.


