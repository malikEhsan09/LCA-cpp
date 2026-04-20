import tkinter as tk
from tkinter import filedialog, messagebox
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import subprocess
import glob

class INS_GUI:
    def __init__(self, root):
        self.root = root
        self.root.title("INS/GNSS Loosely Coupled Integration - Visualization")
        self.root.geometry("650x550")

        # Data containers
        self.config = None
        self.errors_df = None
        self.traj_df = None
        self.gnss_ref_df = None
        self.biases_df = None
        self.outages = []
        self.config_dir = ""

        # Build GUI
        self.create_widgets()

    def create_widgets(self):
        # Title
        title = tk.Label(self.root, text="INS/GNSS Loosely Coupled Integration",
                         font=("Arial", 16))
        title.pack(pady=10)

        # Dataset selection frame
        frame = tk.Frame(self.root)
        frame.pack(pady=10, padx=10, fill=tk.X)

        tk.Label(frame, text="Select dataset:").grid(row=0, column=0, padx=5, sticky=tk.W, pady=5)

        # Scan for config files in the same directory as the script
        script_dir = os.path.dirname(__file__)
        config_files = glob.glob(os.path.join(script_dir, "DS*_config.txt"))
        self.dataset_vars = []
        self.dataset_paths = []
        row = 0
        for idx, cfg_path in enumerate(config_files):
            # Extract dataset name from filename (e.g., DS1, DS2)
            base = os.path.basename(cfg_path)
            ds_name = base.replace("_config.txt", "")
            var = tk.IntVar()
            cb = tk.Checkbutton(frame, text=ds_name, variable=var,
                                command=lambda v=var, others=self.dataset_vars: self._only_one_selected(v, others))
            cb.grid(row=row+1, column=0, padx=5, sticky=tk.W, pady=2)
            self.dataset_vars.append(var)
            self.dataset_paths.append(cfg_path)
            row += 1

        if not self.dataset_vars:
            tk.Label(frame, text="No DS*_config.txt files found in current directory.",
                     fg="red").grid(row=row+1, column=0, padx=5, pady=5)

        # Buttons
        btn_frame = tk.Frame(self.root)
        btn_frame.pack(pady=10)

        tk.Button(btn_frame, text="Run Simulation", command=self.run_simulation,
                  width=15).pack(side=tk.LEFT, padx=5)
        tk.Button(btn_frame, text="Exit", command=self.root.quit,
                  width=15).pack(side=tk.LEFT, padx=5)

        # Status bar
        self.status = tk.Label(self.root, text="Ready", bd=1, relief=tk.SUNKEN, anchor=tk.W)
        self.status.pack(side=tk.BOTTOM, fill=tk.X)

    def _only_one_selected(self, selected_var, all_vars):
        """Ensure only one checkbox is selected at a time."""
        for var in all_vars:
            if var != selected_var:
                var.set(0)

    def run_simulation(self):
        # Find which dataset is selected
        selected_idx = None
        for i, var in enumerate(self.dataset_vars):
            if var.get() == 1:
                selected_idx = i
                break
        if selected_idx is None:
            messagebox.showerror("Error", "Please select a dataset.")
            return
        config_file = self.dataset_paths[selected_idx]

        exe = "lca_sim.exe"
        self.status.config(text="Running simulation...")
        self.root.update()

        try:
            # Run executable with config file as argument
            result = subprocess.run(
                [exe, config_file],
                capture_output=True,
                text=True,
                timeout=600
            )
            if result.returncode != 0:
                messagebox.showerror("Simulation Error",
                                     f"Executable failed:\n{result.stderr}")
                self.status.config(text="Simulation failed")
                return
            self.status.config(text="Simulation completed. Parsing data and plotting...")
        except subprocess.TimeoutExpired:
            messagebox.showerror("Timeout", "Simulation took too long ( > 10 minutes).")
            self.status.config(text="Simulation timeout")
            return
        except Exception as e:
            messagebox.showerror("Error", f"Failed to run simulation:\n{str(e)}")
            self.status.config(text="Error running simulation")
            return

        # Parse output from simulation
        errors_df, traj_df, gnss_ref_df = self.parse_simulation_output(result.stdout)
        if errors_df is None:
            messagebox.showerror("Error", "Failed to parse simulation output.")
            self.status.config(text="Error parsing simulation output")
            return
        self.errors_df = errors_df
        self.traj_df = traj_df
        self.gnss_ref_df = gnss_ref_df
        # Parse config for outages (if not already set)
        try:
            self.config = self.parse_config(config_file)
        except Exception:
            self.config = {'outages': []}
        self.status.config(text="Data parsed. Plotting...")
        self.show_plots()

    def parse_simulation_output(self, output):
        """Parse stdout from simulation and return DataFrames for errors, traj, gnss_ref."""
        import io
        in_errors = in_traj = in_gnss = False
        errors_lines, traj_lines, gnss_lines = [], [], []
        for line in output.splitlines():
            line = line.strip()
            if line == "BEGIN_ERRORS":
                in_errors = True
                continue
            if line == "END_ERRORS":
                in_errors = False
                continue
            if line == "BEGIN_TRAJ":
                in_traj = True
                continue
            if line == "END_TRAJ":
                in_traj = False
                continue
            if line == "BEGIN_GNSS_REF":
                in_gnss = True
                continue
            if line == "END_GNSS_REF":
                in_gnss = False
                continue
            if in_errors:
                errors_lines.append(line)
            if in_traj:
                traj_lines.append(line)
            if in_gnss:
                gnss_lines.append(line)
        errors_df = pd.read_csv(io.StringIO("\n".join(errors_lines))) if errors_lines else None
        traj_df = pd.read_csv(io.StringIO("\n".join(traj_lines))) if traj_lines else None
        gnss_ref_df = pd.read_csv(io.StringIO("\n".join(gnss_lines))) if gnss_lines else None
        return errors_df, traj_df, gnss_ref_df

    def parse_config(self, filename):
        """Read dataset name and outage intervals from config file."""
        with open(filename, 'r') as f:
            lines = f.readlines()

        config = {'outages': []}
        for line in lines:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            if '=' not in line:
                continue
            key, value = line.split('=', 1)
            key = key.strip()
            value = value.strip()
            if key == 'dataset_name':
                config['dataset_name'] = value
            elif key.startswith('outage_') and key != 'outage_intervals_count':
                parts = value.split(',')
                if len(parts) == 2:
                    try:
                        start = float(parts[0])
                        end = float(parts[1])
                        config['outages'].append((start, end))
                    except:
                        pass
        return config

    def compute_statistics(self):
        """Compute RMS and max errors for non-outage and end-of-outage periods."""
        if self.errors_df is None or self.config is None or 'outages' not in self.config:
            return None, None, None

        # Non-outage mask
        non_outage_mask = pd.Series([True] * len(self.errors_df))
        for start, end in self.config.get('outages', []):
            non_outage_mask &= ~((self.errors_df['time'] >= start) &
                                 (self.errors_df['time'] <= end))

        non_outage = self.errors_df[non_outage_mask]
        if len(non_outage) == 0:
            print("No non-outage samples.")
            return non_outage, (0,0,0,0), (0,0,0,0)

        horz_rms = np.sqrt(np.mean(non_outage['horz_error_m']**2))
        horz_max = non_outage['horz_error_m'].max()
        vert_rms = np.sqrt(np.mean(non_outage['vert_error_m']**2))
        vert_max = non_outage['vert_error_m'].max()


        # End-of-outage errors at start+19.8s (or closest within outage)
        end_outage_errors = []
        for start, end in self.config['outages']:
            target_time = start + 19.8
            # Only consider times within the outage interval
            mask = (self.errors_df['time'] >= start) & (self.errors_df['time'] <= end)
            outage_df = self.errors_df[mask]
            if not outage_df.empty:
                # Find the row with time >= target_time, but <= end
                after_target = outage_df[outage_df['time'] >= target_time]
                if not after_target.empty:
                    # Take the first sample at or after target_time
                    row = after_target.iloc[0]
                else:
                    # If no sample at/after target_time, take the last sample in outage
                    row = outage_df.iloc[-1]
                end_outage_errors.append([row['time'], row['horz_error_m'], row['vert_error_m']])

        if end_outage_errors:
            eo_df = pd.DataFrame(end_outage_errors, columns=['time','horz_error_m','vert_error_m'])
            eo_horz_rms = np.sqrt(np.mean(eo_df['horz_error_m']**2))
            eo_horz_max = eo_df['horz_error_m'].max()
            eo_vert_rms = np.sqrt(np.mean(eo_df['vert_error_m']**2))
            eo_vert_max = eo_df['vert_error_m'].max()
        else:
            eo_horz_rms = eo_horz_max = eo_vert_rms = eo_vert_max = 0.0

        return non_outage, (horz_rms, horz_max, vert_rms, vert_max), \
               (eo_horz_rms, eo_horz_max, eo_vert_rms, eo_vert_max)

    def show_plots(self):
        if self.errors_df is None:
            messagebox.showerror("Error", "No data loaded. Please load data first.")
            return

        # Compute statistics
        non_outage, (hrms, hmax, vrms, vmax), (eohrms, eohmax, eovrms, eovmax) = \
            self.compute_statistics()

        # Compute end-of-outage points for markers (same as used in statistics)
        end_outage_points = []  # list of (time, horz_error, vert_error)
        for start, end in self.config.get('outages', []):
            target_time = start + 19.8
            mask = (self.errors_df['time'] >= start) & (self.errors_df['time'] <= end)
            outage_df = self.errors_df[mask]
            if not outage_df.empty:
                after_target = outage_df[outage_df['time'] >= target_time]
                if not after_target.empty:
                    row = after_target.iloc[0]
                else:
                    row = outage_df.iloc[-1]
                end_outage_points.append((row['time'], row['horz_error_m'], row['vert_error_m']))

        # --------------------------------------------------------------------
        # Figure 1: Trajectory map (separate window)
        # --------------------------------------------------------------------
        if self.traj_df is not None and self.gnss_ref_df is not None:
            import matplotlib.pyplot as plt
            import numpy as np

            # Create a figure for the map only
            fig_map = plt.figure(figsize=(10, 10))
            ax_map = fig_map.add_subplot(111, aspect='equal')

            # Compute data bounds with a margin (5% of range on each side)
            min_lat = min(self.traj_df['lat_deg'].min(), self.gnss_ref_df['lat_deg'].min())
            max_lat = max(self.traj_df['lat_deg'].max(), self.gnss_ref_df['lat_deg'].max())
            min_lon = min(self.traj_df['lon_deg'].min(), self.gnss_ref_df['lon_deg'].min())
            max_lon = max(self.traj_df['lon_deg'].max(), self.gnss_ref_df['lon_deg'].max())
            lat_margin = 0.05 * (max_lat - min_lat) if (max_lat - min_lat) > 0 else 0.001
            lon_margin = 0.05 * (max_lon - min_lon) if (max_lon - min_lon) > 0 else 0.001
            bounds = (min_lon - lon_margin, min_lat - lat_margin,
                    max_lon + lon_margin, max_lat + lat_margin)

            try:
                import geopandas as gpd
                import contextily as ctx
                from shapely.geometry import Point

                # Convert to Web Mercator for basemap
                gdf_est = gpd.GeoDataFrame(
                    geometry=[Point(xy) for xy in zip(self.traj_df['lon_deg'], self.traj_df['lat_deg'])],
                    crs='EPSG:4326')
                gdf_est = gdf_est.to_crs(epsg=3857)
                gdf_gnss = gpd.GeoDataFrame(
                    geometry=[Point(xy) for xy in zip(self.gnss_ref_df['lon_deg'], self.gnss_ref_df['lat_deg'])],
                    crs='EPSG:4326')
                gdf_gnss = gdf_gnss.to_crs(epsg=3857)

                # Plot the data
                gdf_est.plot(ax=ax_map, color='blue', markersize=2, label='Estimated')
                gdf_gnss.plot(ax=ax_map, color='red', markersize=2, label='GNSS (valid)')

                # Add basemap
                ctx.add_basemap(ax_map, crs=gdf_est.crs.to_string(),
                                source=ctx.providers.OpenStreetMap.Mapnik)

                # Set axes limits to the padded bounds (converted to Web Mercator)
                from shapely.geometry import box
                bbox = box(bounds[0], bounds[1], bounds[2], bounds[3], ccw=True)
                bbox_3857 = gpd.GeoSeries([bbox], crs='EPSG:4326').to_crs(epsg=3857).total_bounds
                ax_map.set_xlim(bbox_3857[0], bbox_3857[2])
                ax_map.set_ylim(bbox_3857[1], bbox_3857[3])

                ax_map.set_title('Trajectory with OpenStreetMap Basemap')
                ax_map.legend()

            except Exception as e:
                # Fallback: plot without basemap
                print(f"Could not add basemap: {e}. Plotting without map.")
                ax_map.plot(self.traj_df['lon_deg'], self.traj_df['lat_deg'], 'b.', markersize=1, label='Estimated')
                ax_map.plot(self.gnss_ref_df['lon_deg'], self.gnss_ref_df['lat_deg'], 'r.', markersize=1, label='GNSS (valid)')
                ax_map.set_xlim(bounds[0], bounds[2])
                ax_map.set_ylim(bounds[1], bounds[3])
                ax_map.set_xlabel('Longitude (deg)')
                ax_map.set_ylabel('Latitude (deg)')
                ax_map.set_title('Trajectory')
                ax_map.grid(True)
                ax_map.legend()

            # Maximize map window
            try:
                fig_map.canvas.manager.window.state('zoomed')
            except AttributeError:
                pass  # fallback for non-TkAgg backends

            plt.show()  # Show the map figure

        # --------------------------------------------------------------------
        # Figure 2: Statistics + Error plots (single window)
        # --------------------------------------------------------------------
        import matplotlib.pyplot as plt
        from matplotlib.gridspec import GridSpec

        fig = plt.figure(figsize=(14, 10), constrained_layout=True)
        # Set window title
        try:
            fig.canvas.manager.set_window_title('Error Analysis')
        except:
            pass  # fallback for some backends

        # Grid: 3 rows, 2 columns
        # Row 0: statistics (span both columns)
        # Row 1: left: horizontal error; right: velocity error (top part)
        # Row 2: left: vertical error; right: velocity error (bottom part)
        gs = GridSpec(3, 2, height_ratios=[0.5, 1, 1], figure=fig)

        # Statistics subplot (top, spanning both columns)
        ax_stat = fig.add_subplot(gs[0, :])
        ax_stat.axis('off')
        # Left: End-of-outage stats
        outage_text = (
            f"=== End-of-outage drift ===\n"
            f"Horizontal RMS : {eohrms:.2f} m\n"
            f"Horizontal Max : {eohmax:.2f} m\n"
            f"Height RMS     : {eovrms:.2f} m\n"
            f"Height Max     : {eovmax:.2f} m"
        )
        # Right: Non-outage stats
        non_outage_text = (
            f"=== Non-outage periods ===\n"
            f"Horizontal RMS : {hrms:.2f} m\n"
            f"Horizontal Max : {hmax:.2f} m\n"
            f"Height RMS     : {vrms:.2f} m\n"
            f"Height Max     : {vmax:.2f} m"
        )
        # Place outage stats on left, non-outage on right
        # Center in left and right halves
        ax_stat.text(0.25, 0.5, outage_text, fontsize=12, va='center', ha='center',
                family='monospace', transform=ax_stat.transAxes)
        ax_stat.text(0.75, 0.5, non_outage_text, fontsize=12, va='center', ha='center',
                family='monospace', transform=ax_stat.transAxes)
        ax_stat.set_title('Performance Statistics', fontsize=14)

        # Horizontal error (row1, col0)
        ax_horz = fig.add_subplot(gs[1, 0])
        # Exclude errors > 500m for better visibility (but markers are shown regardless)
        pos_mask = (self.errors_df['horz_error_m'].abs() <= 500) & (self.errors_df['vert_error_m'].abs() <= 500)
        filtered_horz = self.errors_df[pos_mask]
        ax_horz.scatter(filtered_horz['time'], filtered_horz['horz_error_m'],
                        c='b', marker='.', s=1, label='Horizontal error')
        for start, end in self.config.get('outages', []):
            ax_horz.axvspan(start, end, alpha=0.3, color='red',
                            label='Outage' if start == self.config['outages'][0][0] else "")
        # Add end-of-outage markers (hollow circles)
        if end_outage_points:
            eo_times = [p[0] for p in end_outage_points]
            eo_horz = [p[1] for p in end_outage_points]
            ax_horz.scatter(eo_times, eo_horz, edgecolors='red', facecolors='none', marker='o', s=50,
                            label='End-of-outage (20s)')
        ax_horz.set_xlabel('GPS time (s)')
        ax_horz.set_ylabel('Error (m)')
        ax_horz.set_title('Horizontal Error')
        if not filtered_horz.empty:
            h_low, h_high = np.percentile(filtered_horz['horz_error_m'], [0.5, 99.5])
            ax_horz.set_ylim(h_low, h_high)
        ax_horz.grid(True)
        ax_horz.legend()

        # Vertical error (row2, col0)
        ax_vert = fig.add_subplot(gs[2, 0])
        filtered_vert = self.errors_df[pos_mask]
        ax_vert.scatter(filtered_vert['time'], filtered_vert['vert_error_m'],
                        c='r', marker='.', s=1, label='Vertical error')
        for start, end in self.config.get('outages', []):
            ax_vert.axvspan(start, end, alpha=0.3, color='red',
                            label='Outage' if start == self.config['outages'][0][0] else "")
        # Add end-of-outage markers (hollow circles)
        if end_outage_points:
            eo_times = [p[0] for p in end_outage_points]
            eo_vert = [p[2] for p in end_outage_points]
            ax_vert.scatter(eo_times, eo_vert, edgecolors='red', facecolors='none', marker='o', s=50,
                            label='End-of-outage (20s)')
        ax_vert.set_xlabel('GPS time (s)')
        ax_vert.set_ylabel('Error (m)')
        ax_vert.set_title('Vertical Error')
        if not filtered_vert.empty:
            v_low, v_high = np.percentile(filtered_vert['vert_error_m'], [0.5, 99.5])
            ax_vert.set_ylim(v_low, v_high)
        ax_vert.grid(True)
        ax_vert.legend()

        # Velocity errors (spanning rows 1-2, col1)
        ax_vel = fig.add_subplot(gs[1:, 1])
        if 'vn_error_mps' in self.errors_df.columns and 've_error_mps' in self.errors_df.columns:
            filtered_vel = self.errors_df[pos_mask]
            ax_vel.scatter(filtered_vel['time'], filtered_vel['vn_error_mps'],
                        c='g', marker='.', s=1, label='V_N error')
            ax_vel.scatter(filtered_vel['time'], filtered_vel['ve_error_mps'],
                        c='m', marker='.', s=1, label='V_E error')
            for start, end in self.config.get('outages', []):
                ax_vel.axvspan(start, end, alpha=0.3, color='red',
                            label='Outage' if start == self.config['outages'][0][0] else "")
            ax_vel.set_xlabel('GPS time (s)')
            ax_vel.set_ylabel('Velocity error (m/s)')
            ax_vel.set_title('Velocity Errors (North/East)')
            if not filtered_vel.empty:
                vn_low, vn_high = np.percentile(filtered_vel['vn_error_mps'], [0.5, 99.5])
                ve_low, ve_high = np.percentile(filtered_vel['ve_error_mps'], [0.5, 99.5])
                vmin = min(vn_low, ve_low)
                vmax = max(vn_high, ve_high)
                ax_vel.set_ylim(vmin, vmax)
            ax_vel.grid(True)
            ax_vel.legend()
        else:
            ax_vel.set_title('Velocity error columns not found in errors file.')

        # Maximize error analysis window
        try:
            fig.canvas.manager.window.state('zoomed')
        except AttributeError:
            pass

        plt.show()


if __name__ == "__main__":
    root = tk.Tk()
    app = INS_GUI(root)
    root.mainloop()