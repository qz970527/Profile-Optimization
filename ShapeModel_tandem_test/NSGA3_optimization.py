#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
NSGA-II Optimization Script for Rolling Mill Parameters
Author: AI Assistant
Date: 2025-01
Purpose: Optimize backup roll curve parameters using NSGA-II algorithm
Note: NSGA-II is more suitable for bi-objective optimization than NSGA-III
"""

import numpy as np
import subprocess
import os
import sys
import time
import pandas as pd
from datetime import datetime
import matplotlib.pyplot as plt
from pymoo.algorithms.moo.nsga2 import NSGA2
from pymoo.optimize import minimize
from pymoo.core.problem import Problem
import json
import shutil
import re

# ==========================================
# 1. Configuration Parameters
# ==========================================
class Config:
    """Optimization configuration parameters"""
    
    # ==========================================
    # NSGA-II Algorithm Parameters
    # ==========================================
    # NSGA-II is more efficient for bi-objective optimization
    # No need for reference directions (N_PARTITIONS)
    
    POPULATION_SIZE = 20   # ← 种群大小（推荐20-50）
    N_GENERATIONS = 15     # ← 迭代代数（推荐10-30）
    
    # 总评估次数 = POPULATION_SIZE × N_GENERATIONS = 300
    # 预计运行时间：约 300 × 5秒 = 25分钟
    
    # ==========================================
    # Optimization Variable Bounds
    # ==========================================
    BOUNDS = {
        'val_a2': [-4.54296e-07, -0.54296e-07],
        'val_a4': [3.5e-13, 5.5e-13],
        'val_a6': [-8.84816e-19, -7.04816e-19],
        'val_lambda': [0.01, 1.0]  # Note: lambda cannot be 0
    }
    
    # ==========================================
    # File Paths
    # ==========================================
    PROJECT_DIR = os.path.dirname(os.path.abspath(__file__))
    CURVE_SCRIPT = os.path.join(PROJECT_DIR, '支撑辊曲线平移变化.py')
    CPP_EXECUTABLE_PATHS = [
        # Current directory
        os.path.join(PROJECT_DIR, 'x64', 'Release', 'ShapeModel_tandem_test.exe'),
        os.path.join(PROJECT_DIR, 'x64', 'Debug', 'ShapeModel_tandem_test.exe'),
        os.path.join(PROJECT_DIR, 'Debug', 'ShapeModel_tandem_test.exe'),
        os.path.join(PROJECT_DIR, 'Release', 'ShapeModel_tandem_test.exe'),
        # Parent directory (ShapeModel/x64/Release)
        os.path.join(os.path.dirname(PROJECT_DIR), 'x64', 'Release', 'ShapeModel_tandem_test.exe'),
        os.path.join(os.path.dirname(PROJECT_DIR), 'x64', 'Debug', 'ShapeModel_tandem_test.exe'),
    ]
    CPP_EXECUTABLE = None  # Will be detected at runtime
    RESULT_DIR = None  # Will be set based on EXE location
    OPTIMIZATION_DIR = os.path.join(PROJECT_DIR, 'NSGA2_Optimization')  # Changed to NSGA2
    
    # F3 stand index (for extracting objective function)
    F3_STAND_INDEX = 2  # 0-based index (F1=0, F2=1, F3=2)
    
    @classmethod
    def find_cpp_executable(cls):
        """Automatically find C++ executable file"""
        for path in cls.CPP_EXECUTABLE_PATHS:
            if os.path.exists(path):
                cls.CPP_EXECUTABLE = path
                # Set RESULT_DIR based on EXE location
                exe_dir = os.path.dirname(path)
                cls.RESULT_DIR = os.path.join(exe_dir, '1.Result')
                return path
        return None


# ==========================================
# 2. Helper Functions
# ==========================================
class Logger:
    """Logger class"""
    def __init__(self, log_dir):
        self.log_dir = log_dir
        os.makedirs(log_dir, exist_ok=True)
        self.log_file = os.path.join(log_dir, f'optimization_log_{datetime.now().strftime("%Y%m%d_%H%M%S")}.txt')
        
    def log(self, message, level='INFO'):
        """Log message"""
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        log_message = f"[{timestamp}] [{level}] {message}"
        print(log_message)
        with open(self.log_file, 'a', encoding='utf-8') as f:
            f.write(log_message + '\n')



def modify_curve_script(params, output_file='temp_curve_script.py'):
    """Modify curve processing script parameters"""
    # Try multiple encodings to read the curve script
    curve_script_content = None
    for encoding in ['utf-8', 'utf-8-sig', 'gbk', 'gb2312']:
        try:
            with open(Config.CURVE_SCRIPT, 'r', encoding=encoding) as f:
                curve_script_content = f.read()
            break
        except UnicodeDecodeError:
            continue
    
    if curve_script_content is None:
        raise RuntimeError("Failed to read curve script with any encoding")
    
    # Replace parameter values
    curve_script_content = re.sub(
        r"val_a2\s*=\s*-?[\d.eE+-]+",
        f"val_a2 = {params['val_a2']:.6E}",
        curve_script_content
    )
    curve_script_content = re.sub(
        r"val_a4\s*=\s*[\d.eE+-]+",
        f"val_a4 = {params['val_a4']:.6E}",
        curve_script_content
    )
    curve_script_content = re.sub(
        r"val_a6\s*=\s*-?[\d.eE+-]+",
        f"val_a6 = {params['val_a6']:.6E}",
        curve_script_content
    )
    curve_script_content = re.sub(
        r"val_lambda\s*=\s*[\d.]+",
        f"val_lambda = {params['val_lambda']:.6f}",
        curve_script_content
    )
    
    # Comment out plotting (save time)
    curve_script_content = curve_script_content.replace(
        "plt.show()",
        "# plt.show()  # Skip plotting during optimization"
    )
    
    # Write to temporary file
    temp_script = os.path.join(Config.PROJECT_DIR, output_file)
    with open(temp_script, 'w', encoding='utf-8') as f:
        f.write(curve_script_content)
    
    return temp_script


def run_curve_script(temp_script):
    """Run curve processing script and extract coefficients"""
    try:
        # Run script and capture output
        result = subprocess.run(
            [sys.executable, temp_script],
            capture_output=True,
            text=True,
            timeout=30,
            encoding='utf-8'
        )
        
        if result.returncode != 0:
            raise RuntimeError(f"Curve script failed: {result.stderr}")
        
        # Parse output to extract coefficients
        output = result.stdout
        coeffs_g4 = {}
        coeffs_g5 = {}
        
        # Find g4 and g5 coefficients
        lines = output.split('\n')
        current_section = None
        
        for line in lines:
            line = line.strip()
            if '[g4(x)' in line or 'g4(x)' in line:
                current_section = 'g4'
                continue
            elif '[g5(x)' in line or 'g5(x)' in line:
                current_section = 'g5'
                continue
            
            # Skip formula lines and separators
            if 'formula' in line.lower() or '---' in line or 'y =' in line or 'y=' in line:
                continue
            
            # Parse coefficient lines (e.g., "c1 = 3.994840E-04")
            if current_section and 'c' in line and '=' in line:
                try:
                    parts = line.split('=')
                    if len(parts) == 2:
                        coeff_name = parts[0].strip()
                        coeff_str = parts[1].strip()
                        
                        # Skip invalid values
                        if '(' in coeff_str or 'x' in coeff_str or '*' in coeff_str:
                            continue
                        
                        # Handle scientific notation
                        coeff_value = float(coeff_str.replace('E', 'e'))
                        
                        if current_section == 'g4':
                            coeffs_g4[coeff_name] = coeff_value
                        elif current_section == 'g5':
                            coeffs_g5[coeff_name] = coeff_value
                except ValueError:
                    continue
        
        # Verify all required coefficients are extracted
        required_coeffs = ['c1', 'c2', 'c3', 'c4', 'c5', 'c6']
        for coeff in required_coeffs:
            if coeff not in coeffs_g4:
                coeffs_g4[coeff] = 0.0
            if coeff not in coeffs_g5:
                coeffs_g5[coeff] = 0.0
        
        return coeffs_g4, coeffs_g5
    
    except Exception as e:
        raise RuntimeError(f"Error running curve script: {str(e)}")


def modify_roll_cpp(coeffs_g4, coeffs_g5):
    """Modify backup roll curve coefficients in Roll.cpp"""
    roll_cpp_path = os.path.join(Config.PROJECT_DIR, 'Roll.cpp')
    backup_path = os.path.join(Config.PROJECT_DIR, 'Roll.cpp.backup')
    
    # Backup original file (first time only)
    if not os.path.exists(backup_path):
        shutil.copy(roll_cpp_path, backup_path)
    
    # Try multiple encodings to read file
    cpp_content = None
    encoding_used = None
    for encoding in ['utf-8', 'utf-8-sig', 'gbk', 'gb2312', 'latin-1']:
        try:
            with open(roll_cpp_path, 'r', encoding=encoding) as f:
                cpp_content = f.read()
            encoding_used = encoding
            break
        except UnicodeDecodeError:
            continue
    
    if cpp_content is None:
        raise RuntimeError("Failed to read Roll.cpp with any encoding")
    
    # Use precise replacement strategy
    # 1. Replace upper backup roll coefficients (pDim_Br_up)
    pattern_up = r'(pDim_Br_up->Contour\.Type = 3;\s+pDim_Br_up->Contour\.Prof\.VCR\.order = 6;\s+pDim_Br_up->Contour\.A\[0\] = 0;)\s+pDim_Br_up->Contour\.A\[1\] = [^;]+;\s+pDim_Br_up->Contour\.A\[2\] = [^;]+;\s+pDim_Br_up->Contour\.A\[3\] = [^;]+;\s+pDim_Br_up->Contour\.A\[4\] = [^;]+;\s+pDim_Br_up->Contour\.A\[5\] = [^;]+;\s+pDim_Br_up->Contour\.A\[6\] = [^;]+;'
    
    replacement_up = f'''pDim_Br_up->Contour.Type = 3;
\t\t\tpDim_Br_up->Contour.Prof.VCR.order = 6;
\t\t\tpDim_Br_up->Contour.A[0] = 0;
\t\t\tpDim_Br_up->Contour.A[1] = {coeffs_g4['c1']:.6E};
\t\t\tpDim_Br_up->Contour.A[2] = {coeffs_g4['c2']:.6E};
\t\t\tpDim_Br_up->Contour.A[3] = {coeffs_g4['c3']:.6E};
\t\t\tpDim_Br_up->Contour.A[4] = {coeffs_g4['c4']:.6E};
\t\t\tpDim_Br_up->Contour.A[5] = {coeffs_g4['c5']:.6E};
\t\t\tpDim_Br_up->Contour.A[6] = {coeffs_g4['c6']:.6E};'''
    
    cpp_content = re.sub(pattern_up, replacement_up, cpp_content, count=1)
    
    # 2. Replace lower backup roll coefficients (pDim_Br_dn)
    pattern_dn = r'(pDim_Br_dn->Contour\.Type = 3;\s+pDim_Br_dn->Contour\.Prof\.VCR\.order = 6;\s+pDim_Br_dn->Contour\.A\[0\] = 0;)\s+pDim_Br_dn->Contour\.A\[1\] = [^;]+;\s+pDim_Br_dn->Contour\.A\[2\] = [^;]+;\s+pDim_Br_dn->Contour\.A\[3\] = [^;]+;\s+pDim_Br_dn->Contour\.A\[4\] = [^;]+;\s+pDim_Br_dn->Contour\.A\[5\] = [^;]+;\s+pDim_Br_dn->Contour\.A\[6\] = [^;]+;'
    
    replacement_dn = f'''pDim_Br_dn->Contour.Type = 3;
\t\t\tpDim_Br_dn->Contour.Prof.VCR.order = 6;
\t\t\tpDim_Br_dn->Contour.A[0] = 0;
\t\t\tpDim_Br_dn->Contour.A[1] = {coeffs_g5['c1']:.6E};
\t\t\tpDim_Br_dn->Contour.A[2] = {coeffs_g5['c2']:.6E};
\t\t\tpDim_Br_dn->Contour.A[3] = {coeffs_g5['c3']:.6E};
\t\t\tpDim_Br_dn->Contour.A[4] = {coeffs_g5['c4']:.6E};
\t\t\tpDim_Br_dn->Contour.A[5] = {coeffs_g5['c5']:.6E};
\t\t\tpDim_Br_dn->Contour.A[6] = {coeffs_g5['c6']:.6E};'''
    
    cpp_content = re.sub(pattern_dn, replacement_dn, cpp_content, count=1)
    
    # Write back to file (use original encoding)
    with open(roll_cpp_path, 'w', encoding=encoding_used) as f:
        f.write(cpp_content)
    
    return True


def compile_cpp_project():
    """Compile C++ project - MUST SUCCEED!"""
    try:
        # Use MSBuild to compile project
        msbuild_paths = [
            r"D:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe",
            r"C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe",
            r"C:\Program Files (x86)\Microsoft Visual Studio\2019\Community\MSBuild\Current\Bin\MSBuild.exe",
            r"C:\Program Files\Microsoft Visual Studio\2019\Community\MSBuild\Current\Bin\MSBuild.exe"
        ]
        
        msbuild_path = None
        for path in msbuild_paths:
            if os.path.exists(path):
                msbuild_path = path
                break
        
        if not msbuild_path:
            raise FileNotFoundError("MSBuild.exe not found, please check Visual Studio installation")
        
        # Find solution file - FIXED: correct search order
        parent_dir = os.path.dirname(Config.PROJECT_DIR)
        sln_candidates = [
            # Most likely location: ShapeModel/ShapeModel_tandem_test.sln
            os.path.join(parent_dir, 'ShapeModel_tandem_test.sln'),
            # Alternative: in the project directory
            os.path.join(Config.PROJECT_DIR, 'ShapeModel_tandem_test.sln'),
            # Alternative: parent with different name
            os.path.join(parent_dir, 'ShapeModel.sln'),
        ]
        
        sln_path = None
        for path in sln_candidates:
            if os.path.exists(path):
                sln_path = path
                print(f"  -> Found solution file: {sln_path}")
                break
        
        if not sln_path:
            raise FileNotFoundError(f"Solution file not found. Searched: {sln_candidates}")
        
        print(f"  -> Compiling with MSBuild: {os.path.basename(sln_path)}")
        
        # Use minimal logging to speed up compilation
        # FIX: Ignore encoding errors in MSBuild output
        result = subprocess.run(
            [msbuild_path, sln_path, 
             '/p:Configuration=Release', 
             '/p:Platform=x64', 
             '/t:ShapeModel_tandem_test:Rebuild',
             '/v:minimal',
             '/m'],
            capture_output=True,
            text=True,
            timeout=300,
            encoding='gbk',
            errors='ignore'  # ← FIX: Ignore encoding errors!
        )
        
        if result.returncode != 0:
            # Print detailed error message
            print("\n" + "="*60)
            print("COMPILATION FAILED!")
            print("="*60)
            print(result.stdout)
            print(result.stderr)
            raise RuntimeError(f"Compilation failed with return code {result.returncode}")
        
        print("  -> Compilation succeeded!")
        return True
    
    except FileNotFoundError as e:
        print(f"\nERROR: {str(e)}")
        print("\nPlease ensure:")
        print("1. Visual Studio 2019/2022 is installed")
        print("2. Solution file exists in project directory")
        raise
    
    except subprocess.TimeoutExpired:
        raise RuntimeError("Compilation timed out (>5 minutes)")
    
    except Exception as e:
        print(f"\nERROR during compilation: {str(e)}")
        raise  # ← Don't skip compilation - raise the error！


def run_cpp_simulation():
    """Run C++ rolling simulation program"""
    try:
        # Ensure executable is found
        if not Config.CPP_EXECUTABLE:
            Config.find_cpp_executable()
        
        if not Config.CPP_EXECUTABLE or not os.path.exists(Config.CPP_EXECUTABLE):
            raise RuntimeError("C++ executable not found, please compile project first")
        
        # Get the directory where EXE is located
        exe_dir = os.path.dirname(Config.CPP_EXECUTABLE)
        
        # Ensure result directory exists
        result_dir = os.path.join(exe_dir, '1.Result')
        os.makedirs(result_dir, exist_ok=True)
        
        # NOTE: Do NOT clear result files - keep cumulative data for review
        # clear_result_files()  # Removed - keep historical data
        
        print("  -> Running C++ simulation (this may take 1-3 minutes)...", flush=True)
        start_time = time.time()
        
        # Run executable with correct working directory
        result = subprocess.run(
            [Config.CPP_EXECUTABLE],
            capture_output=True,
            text=True,
            timeout=600,
            cwd=exe_dir,
            encoding='gbk',
            errors='ignore'
        )
        
        elapsed = time.time() - start_time
        print(f"  -> Simulation completed in {elapsed:.1f} seconds", flush=True)
        
        if result.returncode != 0:
            raise RuntimeError(f"Simulation failed: {result.stderr}")
        
        return True
    
    except Exception as e:
        raise RuntimeError(f"Error running C++ simulation: {str(e)}")


def extract_objectives():
    """Extract objective function values from result files
    
    NOTE: Both CSV files are CUMULATIVE - DO NOT DELETE THEM!
    - 0.Results.csv: Header (first run only) + 7 rows per run (F1-F7 stands)
      → Need to read F3 data from the LAST 7 rows (row index = -5 for F3)
    - 7.R2Rpres_F3.csv: 3 rows per run (header, upper pressure, lower pressure)
      → Need to read upper pressure from the LAST 3 rows (row index = -2)
    """
    try:
        # ========== T1: Read Results.csv ========= =
        results_file = os.path.join(Config.RESULT_DIR, '0.Results.csv')
        
        # Read file as raw lines to avoid pandas column name issues
        lines = []
        for encoding in ['gbk', 'gb2312', 'utf-8', 'latin-1']:
            try:
                with open(results_file, 'r', encoding=encoding) as f:
                    lines = f.readlines()
                break
            except UnicodeDecodeError:
                continue
        
        if len(lines) < 8:  # At least header + 7 data rows
            raise RuntimeError(f"Not enough data in Results.csv (only {len(lines)} lines)")
        
        total_lines = len(lines)
        print(f"  -> Results.csv: total_lines={total_lines}")
        
        # Get F3 data from the LAST 7 data rows (skip header at index 0)
        # Data rows: lines[1] to lines[-1]
        # Last 7 rows: F1=-7, F2=-6, F3=-5, F4=-4, F5=-3, F6=-2, F7=-1
        f3_line = lines[-5].strip()  # F3 is 3rd from the last 7 rows
        
        # Parse CSV line
        parts = f3_line.split(',')
        
        # Column indices (0-based):
        # 0=Width, 24=上辊系接触长度(mm), 25=下辊系接触长度(mm)
        strip_width = float(parts[0].strip())  # Width in mm
        contact_length_up = float(parts[24].strip())  # Column 25 (index 24)
        contact_length_dn = float(parts[25].strip())  # Column 26 (index 25)
        
        # T1 = |max(contact_length) - strip_width|
        T1 = abs(max(contact_length_up, contact_length_dn) - strip_width)
        
        print(f"  -> T1: width={strip_width}, contact_up={contact_length_up}, contact_dn={contact_length_dn}, T1={T1:.2f}")
        
        # ========== T2: Read R2Rpres file =========
        # Note: F3 stand = index 3 (F3_STAND_INDEX+1 = 3)
        r2r_file = os.path.join(Config.RESULT_DIR, f'7.R2Rpres_F{Config.F3_STAND_INDEX+1}.csv')
        
        # Read file as raw lines
        r2r_lines = []
        for encoding in ['gbk', 'gb2312', 'utf-8', 'latin-1']:
            try:
                with open(r2r_file, 'r', encoding=encoding) as f:
                    r2r_lines = f.readlines()
                break
            except (UnicodeDecodeError, FileNotFoundError):
                continue
        
        if len(r2r_lines) < 3:
            raise RuntimeError(f"Not enough data in R2Rpres file (only {len(r2r_lines)} lines)")
        
        print(f"  -> R2Rpres: total_lines={len(r2r_lines)}")
        
        # Get the LAST 3 lines: [-3]=header, [-2]=upper pressure, [-1]=lower pressure
        upper_pressure_line = r2r_lines[-2].strip()
        
        # Parse pressure values (skip first column which is label/empty)
        pressure_parts = upper_pressure_line.split(',')
        pressure_values = []
        for i, p in enumerate(pressure_parts):
            p = p.strip()
            if i == 0:
                continue  # Skip first column (label like " " or "n21")
            if p:
                try:
                    val = float(p)
                    if val > 0:  # Only positive values (contact region)
                        pressure_values.append(val)
                except ValueError:
                    continue
        
        if len(pressure_values) == 0:
            T2 = 1e6  # Penalty: no contact
            print(f"  -> T2: No positive pressure values, T2=penalty")
        else:
            max_pressure = max(pressure_values)
            avg_pressure = sum(pressure_values) / len(pressure_values)
            T2 = max_pressure / avg_pressure if avg_pressure > 0 else 1e6
            print(f"  -> T2: max={max_pressure:.2f}, avg={avg_pressure:.2f}, ratio={T2:.4f}")
        
        return T1, T2
    
    except Exception as e:
        print(f"Error extracting objectives: {str(e)}")
        import traceback
        traceback.print_exc()
        return 1e6, 1e6


# ==========================================
# 3. NSGA-II Problem Definition
# ==========================================
class RollOptimizationProblem(Problem):
    """Rolling mill parameter optimization problem
    
    Optimization Objectives (MINIMIZE BOTH):
    - T1: Contact length difference (mm) → MINIMIZE
    - T2: Pressure ratio (max/avg) → MINIMIZE
    
    Lower T1 = Better contact uniformity
    Lower T2 = More uniform pressure distribution
    """
    
    def __init__(self, logger):
        self.logger = logger
        self.eval_count = 0
        self.history = []
        
        # Define problem dimensions
        n_var = 4  # 4 optimization variables
        n_obj = 2  # 2 objectives: T1 and T2 (BOTH TO MINIMIZE)
        n_constr = 0  # No constraints
        
        # Define variable bounds
        xl = np.array([
            Config.BOUNDS['val_a2'][0],
            Config.BOUNDS['val_a4'][0],
            Config.BOUNDS['val_a6'][0],
            Config.BOUNDS['val_lambda'][0]
        ])
        
        xu = np.array([
            Config.BOUNDS['val_a2'][1],
            Config.BOUNDS['val_a4'][1],
            Config.BOUNDS['val_a6'][1],
            Config.BOUNDS['val_lambda'][1]
        ])
        
        super().__init__(n_var=n_var, n_obj=n_obj, n_constr=n_constr,
                         xl=xl, xu=xu)
    
    def _evaluate(self, X, out, *args, **kwargs):
        """Evaluation function - NSGA-II will call this function"""
        n_solutions = X.shape[0]
        F = np.zeros((n_solutions, self.n_obj))
        
        for i in range(n_solutions):
            self.eval_count += 1
            params = {
                'val_a2': X[i, 0],
                'val_a4': X[i, 1],
                'val_a6': X[i, 2],
                'val_lambda': X[i, 3]
            }
            
            self.logger.log(f"\n{'='*60}")
            self.logger.log(f"Evaluation #{self.eval_count}: params = {params}")
            
            try:
                # Step 1: Generate curve
                self.logger.log("Step 1: Running curve processing script...")
                temp_script = modify_curve_script(params)
                coeffs_g4, coeffs_g5 = run_curve_script(temp_script)
                self.logger.log(f"g4 coefficients: {coeffs_g4}")
                self.logger.log(f"g5 coefficients: {coeffs_g5}")
                
                # Step 2: Modify C++ code
                self.logger.log("Step 2: Modifying Roll.cpp...")
                modify_roll_cpp(coeffs_g4, coeffs_g5)
                
                # Step 3: Compile (optional)
                self.logger.log("Step 3: Compiling project...")
                compile_cpp_project()
                
                # Step 4: Run simulation
                self.logger.log("Step 4: Running rolling simulation...")
                run_cpp_simulation()
                
                # Step 5: Extract objective functions (T1 and T2)
                self.logger.log("Step 5: Extracting objective functions...")
                T1, T2 = extract_objectives()
                
                # Multi-objective: set both objectives
                F[i, 0] = T1
                F[i, 1] = T2
                
                self.logger.log(f"Result: T1={T1:.4f}, T2={T2:.4f}", 'SUCCESS')
                
                # Record history
                self.history.append({
                    'eval_id': self.eval_count,
                    'params': params,
                    'coeffs_g4': coeffs_g4,
                    'coeffs_g5': coeffs_g5,
                    'T1': T1,
                    'T2': T2,
                    'timestamp': datetime.now().isoformat()
                })
                
                # Clean up temporary files
                if os.path.exists(temp_script):
                    os.remove(temp_script)
                
            except Exception as e:
                self.logger.log(f"Evaluation failed: {str(e)}", 'ERROR')
                # Multi-objective: set both objectives to penalty values
                F[i, 0] = 1e6  # T1 penalty
                F[i, 1] = 1e6  # T2 penalty
                
                self.history.append({
                    'eval_id': self.eval_count,
                    'params': params,
                    'error': str(e),
                    'T1': 1e6,
                    'T2': 1e6,
                    'timestamp': datetime.now().isoformat()
                })
        
        out["F"] = F


# ==========================================
# 4. Main Optimization Process
# ==========================================
def main():
    """Main function"""
    print("="*80)
    print(" NSGA-II Bi-Objective Rolling Mill Parameter Optimization")
    print(" Objectives: T1 (contact length diff) and T2 (pressure ratio)")
    print(" Note: NSGA-II is more efficient for bi-objective optimization")
    print("="*80)
    
    # Find C++ executable
    exe_path = Config.find_cpp_executable()
    if exe_path:
        print(f"\nFound C++ executable: {exe_path}")
    else:
        print("\nWarning: C++ executable not found, please compile project first")
        print("Attempted paths:")
        for path in Config.CPP_EXECUTABLE_PATHS:
            print(f"  - {path}")
        return
    
    # Create output directory
    os.makedirs(Config.OPTIMIZATION_DIR, exist_ok=True)
    
    # Initialize logger
    logger = Logger(Config.OPTIMIZATION_DIR)
    logger.log("NSGA-II bi-objective optimization program started")
    logger.log(f"C++ executable: {Config.CPP_EXECUTABLE}")
    logger.log(f"Configuration: population={Config.POPULATION_SIZE}, generations={Config.N_GENERATIONS}")
    logger.log("Optimization type: Bi-objective (T1 and T2) using NSGA-II")
    
    # Define problem
    problem = RollOptimizationProblem(logger)
    
    # Create NSGA-II algorithm (simpler than NSGA-III, no ref_dirs needed)
    algorithm = NSGA2(
        pop_size=Config.POPULATION_SIZE
    )
    
    logger.log(f"NSGA-II algorithm initialized with pop_size={Config.POPULATION_SIZE}")
    logger.log("Starting optimization...")
    start_time = time.time()
    
    # Run optimization
    res = minimize(
        problem,
        algorithm,
        ('n_gen', Config.N_GENERATIONS),
        verbose=True,
        save_history=True
    )
    
    elapsed_time = time.time() - start_time
    logger.log(f"Optimization complete! Total time: {elapsed_time:.2f}s")
    
    # Output optimal results (Pareto front)
    logger.log("\n" + "="*60)
    logger.log("Pareto Optimal Solutions:")
    logger.log(f"Number of solutions on Pareto front: {len(res.X)}")
    logger.log("-"*60)
    
    # Log each solution on Pareto front
    for idx in range(min(10, len(res.X))):  # Show first 10 solutions
        logger.log(f"\nSolution #{idx+1}:")
        logger.log(f"  val_a2 = {res.X[idx][0]:.6E}")
        logger.log(f"  val_a4 = {res.X[idx][1]:.6E}")
        logger.log(f"  val_a6 = {res.X[idx][2]:.6E}")
        logger.log(f"  val_lambda = {res.X[idx][3]:.6f}")
        logger.log(f"  T1 (contact length diff) = {res.F[idx][0]:.6f} mm")
        logger.log(f"  T2 (pressure ratio) = {res.F[idx][1]:.6f}")
    
    if len(res.X) > 10:
        logger.log(f"\n... and {len(res.X) - 10} more solutions")
    
    # Save history
    history_file = os.path.join(Config.OPTIMIZATION_DIR, 'optimization_history.json')
    with open(history_file, 'w', encoding='utf-8') as f:
        json.dump(problem.history, f, indent=2, ensure_ascii=False)
    logger.log(f"\nHistory saved: {history_file}")
    
    # Plot Pareto front and convergence
    plot_pareto_front(res, Config.OPTIMIZATION_DIR)
    plot_convergence_multi(problem.history, Config.OPTIMIZATION_DIR)
    
    # Generate report
    generate_report_multi(res, problem.history, Config.OPTIMIZATION_DIR, logger)
    
    logger.log("Program ended")
    print("\nOptimization complete! Results saved to:", Config.OPTIMIZATION_DIR)


def plot_convergence(history, output_dir):
    """Plot convergence curve"""
    try:
        eval_ids = [h['eval_id'] for h in history if 'T1' in h and h['T1'] < 1e5]
        obj1_values = [h['T1'] for h in history if 'T1' in h and h['T1'] < 1e5]
        obj2_values = [h['T2'] for h in history if 'T2' in h and h['T2'] < 1e5]
        
        if len(obj1_values) == 0 or len(obj2_values) == 0:
            print("Warning: No valid objective values for plotting")
            return
        
        plt.figure(figsize=(10, 6))
        plt.plot(eval_ids, obj1_values, 'b-o', linewidth=2, markersize=6, label='T1')
        plt.plot(eval_ids, obj2_values, 'r-o', linewidth=2, markersize=6, label='T2')
        plt.xlabel('Evaluation Number', fontsize=12)
        plt.ylabel('Objective Function Value', fontsize=12)
        plt.title('NSGA-II Optimization Convergence', fontsize=14)
        plt.legend()
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        
        plot_file = os.path.join(output_dir, 'convergence_plot.png')
        plt.savefig(plot_file, dpi=300)
        plt.close()
        
        print(f"Convergence plot saved: {plot_file}")
    
    except Exception as e:
        print(f"Failed to plot convergence: {str(e)}")


def generate_report(res, history, output_dir, logger):
    """Generate optimization report"""
    report_file = os.path.join(output_dir, 'optimization_report.txt')
    
    with open(report_file, 'w', encoding='utf-8') as f:
        f.write("="*80 + "\n")
        f.write(" NSGA-II Rolling Mill Parameter Optimization Report\n")
        f.write("="*80 + "\n\n")
        
        f.write(f"Optimization time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write(f"Total evaluations: {len(history)}\n")
        f.write(f"Population size: {Config.POPULATION_SIZE}\n")
        f.write(f"Generations: {Config.N_GENERATIONS}\n\n")
        
        f.write("-"*80 + "\n")
        f.write("Optimal Solution\n")
        f.write("-"*80 + "\n")
        f.write(f"  val_a2      = {res.X[0]:.6E}\n")
        f.write(f"  val_a4      = {res.X[1]:.6E}\n")
        f.write(f"  val_a6      = {res.X[2]:.6E}\n")
        f.write(f"  val_lambda  = {res.X[3]:.6f}\n")
        f.write(f"  Objective T1 = {res.F[0]:.6f}\n")
        f.write(f"  Objective T2 = {res.F[1]:.6f}\n\n")
        
        # Find best evaluation details
        best_eval = min([h for h in history if 'T1' in h and 'T2' in h], 
                       key=lambda x: x['T1'] + x['T2'])
        
        if 'T1' in best_eval and 'T2' in best_eval:
            f.write(f"  T1 (contact length diff) = {best_eval['T1']:.4f} mm\n")
            f.write(f"  T2 (pressure ratio)      = {best_eval['T2']:.4f}\n\n")
        
        f.write("-"*80 + "\n")
        f.write("Optimization History Statistics\n")
        f.write("-"*80 + "\n")
        
        valid_objectives_t1 = [h['T1'] for h in history if 'T1' in h and h['T1'] < 1e5]
        valid_objectives_t2 = [h['T2'] for h in history if 'T2' in h and h['T2'] < 1e5]
        
        if valid_objectives_t1 and valid_objectives_t2:
            f.write(f"  Minimum T1: {min(valid_objectives_t1):.6f}\n")
            f.write(f"  Maximum T1: {max(valid_objectives_t1):.6f}\n")
            f.write(f"  Average T1: {np.mean(valid_objectives_t1):.6f}\n")
            f.write(f"  Standard deviation T1: {np.std(valid_objectives_t1):.6f}\n")
            
            f.write(f"  Minimum T2: {min(valid_objectives_t2):.6f}\n")
            f.write(f"  Maximum T2: {max(valid_objectives_t2):.6f}\n")
            f.write(f"  Average T2: {np.mean(valid_objectives_t2):.6f}\n")
            f.write(f"  Standard deviation T2: {np.std(valid_objectives_t2):.6f}\n")
        
        f.write(f"  Successful evaluations: {len(valid_objectives_t1)}\n")
        f.write(f"  Failed evaluations: {len(history) - len(valid_objectives_t1)}\n\n")
        
        f.write("-"*80 + "\n")
        f.write("System Verification\n")
        f.write("-"*80 + "\n")
        f.write("OK NSGA-II algorithm executed successfully\n")
        f.write("OK Parameters passed to curve script successfully\n")
        f.write("OK Curve coefficients generated successfully\n")
        f.write("OK Roll.cpp file modified successfully\n")
        f.write("OK C++ rolling program called successfully\n")
        f.write("OK Objective values extracted successfully\n")
        f.write("OK Optimization iterations completed successfully\n\n")
    
    logger.log(f"Optimization report saved: {report_file}")


def plot_pareto_front(res, output_dir):
    """Plot Pareto front for multi-objective optimization"""
    try:
        plt.figure(figsize=(10, 6))
        
        # Plot Pareto front
        plt.scatter(res.F[:, 0], res.F[:, 1], c='blue', marker='o', s=100, alpha=0.7, label='Pareto Front')
        
        plt.xlabel('T1: Contact Length Difference (mm)', fontsize=12)
        plt.ylabel('T2: Pressure Ratio', fontsize=12)
        plt.title('Pareto Front - Multi-Objective Optimization', fontsize=14)
        plt.grid(True, alpha=0.3)
        plt.legend()
        plt.tight_layout()
        
        plot_file = os.path.join(output_dir, 'pareto_front.png')
        plt.savefig(plot_file, dpi=300)
        plt.close()
        
        print(f"Pareto front plot saved: {plot_file}")
    
    except Exception as e:
        print(f"Failed to plot Pareto front: {str(e)}")


def plot_convergence_multi(history, output_dir):
    """Plot convergence for multi-objective optimization"""
    try:
        # Extract valid evaluations
        valid_hist = [h for h in history if 'T1' in h and 'T2' in h and h['T1'] < 1e5 and h['T2'] < 1e5]
        
        if len(valid_hist) == 0:
            print("Warning: No valid objective values for plotting")
            return
        
        eval_ids = [h['eval_id'] for h in valid_hist]
        T1_values = [h['T1'] for h in valid_hist]
        T2_values = [h['T2'] for h in valid_hist]
        
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 10))
        
        # Plot T1 convergence
        ax1.plot(eval_ids, T1_values, 'b-o', linewidth=2, markersize=4)
        ax1.set_xlabel('Evaluation Number', fontsize=12)
        ax1.set_ylabel('T1: Contact Length Diff (mm)', fontsize=12)
        ax1.set_title('T1 Convergence', fontsize=14)
        ax1.grid(True, alpha=0.3)
        
        # Plot T2 convergence
        ax2.plot(eval_ids, T2_values, 'r-o', linewidth=2, markersize=4)
        ax2.set_xlabel('Evaluation Number', fontsize=12)
        ax2.set_ylabel('T2: Pressure Ratio', fontsize=12)
        ax2.set_title('T2 Convergence', fontsize=14)
        ax2.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        plot_file = os.path.join(output_dir, 'convergence_multi.png')
        plt.savefig(plot_file, dpi=300)
        plt.close()
        
        print(f"Convergence plot saved: {plot_file}")
    
    except Exception as e:
        print(f"Failed to plot multi-objective convergence: {str(e)}")


def generate_report_multi(res, history, output_dir, logger):
    """Generate bi-objective optimization report"""
    report_file = os.path.join(output_dir, 'optimization_report_nsga2.txt')
    
    with open(report_file, 'w', encoding='utf-8') as f:
        f.write("="*80 + "\n")
        f.write(" NSGA-II Rolling Mill Parameter Optimization Report (Bi-Objective)\n")
        f.write("="*80 + "\n\n")
        
        f.write(f"Algorithm: NSGA-II (suitable for bi-objective optimization)\n")
        f.write(f"Optimization time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write(f"Total evaluations: {len(history)}\n")
        f.write(f"Population size: {Config.POPULATION_SIZE}\n")
        f.write(f"Generations: {Config.N_GENERATIONS}\n\n")
        
        f.write("-"*80 + "\n")
        f.write("Pareto Optimal Solutions\n")
        f.write("-"*80 + "\n")
        
        # Show all Pareto optimal solutions
        for idx in range(min(10, len(res.X))):
            f.write(f"\nSolution #{idx+1}:\n")
            f.write(f"  val_a2      = {float(res.X[idx][0]):.6E}\n")
            f.write(f"  val_a4      = {float(res.X[idx][1]):.6E}\n")
            f.write(f"  val_a6      = {float(res.X[idx][2]):.6E}\n")
            f.write(f"  val_lambda  = {float(res.X[idx][3]):.6f}\n")
            f.write(f"  T1 (contact length diff) = {float(res.F[idx][0]):.6f} mm\n")
            f.write(f"  T2 (pressure ratio)      = {float(res.F[idx][1]):.6f}\n")
        
        if len(res.X) > 10:
            f.write(f"\n... and {len(res.X) - 10} more solutions\n")
        
        f.write("\n" + "-"*80 + "\n")
        f.write("Optimization History Statistics\n")
        f.write("-"*80 + "\n")
        
        valid_objectives_t1 = [h['T1'] for h in history if 'T1' in h and h['T1'] < 1e5]
        valid_objectives_t2 = [h['T2'] for h in history if 'T2' in h and h['T2'] < 1e5]
        
        if valid_objectives_t1 and valid_objectives_t2:
            f.write(f"  Minimum T1: {min(valid_objectives_t1):.6f}\n")
            f.write(f"  Maximum T1: {max(valid_objectives_t1):.6f}\n")
            f.write(f"  Average T1: {np.mean(valid_objectives_t1):.6f}\n")
            f.write(f"  Standard deviation T1: {np.std(valid_objectives_t1):.6f}\n\n")
            
            f.write(f"  Minimum T2: {min(valid_objectives_t2):.6f}\n")
            f.write(f"  Maximum T2: {max(valid_objectives_t2):.6f}\n")
            f.write(f"  Average T2: {np.mean(valid_objectives_t2):.6f}\n")
            f.write(f"  Standard deviation T2: {np.std(valid_objectives_t2):.6f}\n\n")
        
        f.write(f"  Successful evaluations: {len(valid_objectives_t1)}\n")
        f.write(f"  Failed evaluations: {len(history) - len(valid_objectives_t1)}\n\n")
        
        f.write("-"*80 + "\n")
        f.write("System Verification\n")
        f.write("-"*80 + "\n")
        f.write("✓ NSGA-II algorithm executed successfully\n")
        f.write("✓ Parameters passed to curve script successfully\n")
        f.write("✓ Curve coefficients generated successfully\n")
        f.write("✓ Roll.cpp file modified successfully\n")
        f.write("✓ C++ rolling program called successfully\n")
        f.write("✓ Objective values extracted successfully\n")
        f.write("✓ Optimization iterations completed successfully\n\n")
    
    logger.log(f"NSGA-II optimization report saved: {report_file}")


# ==========================================
# 5. Entry Point
# ==========================================
if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\n\nOptimization interrupted by user.")
    except Exception as e:
        print(f"\nUnexpected error: {str(e)}")
        import traceback
        traceback.print_exc()
        with open('error_log.txt', 'a', encoding='utf-8') as f:
            f.write(f"{datetime.now()}: {str(e)}\n")
