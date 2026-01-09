# -*- coding: utf-8 -*-
"""
NSGA-III优化系统 - 预检查和测试脚本
用于验证整个优化流程是否正常工作
"""

import os
import sys
import subprocess
import json
from datetime import datetime

class SystemValidator:
    """系统验证器"""
    
    def __init__(self):
        self.project_dir = os.path.dirname(os.path.abspath(__file__))
        self.checks_passed = 0
        self.checks_total = 0
        self.errors = []
    
    def check(self, description, func):
        """执行一个检查"""
        self.checks_total += 1
        print(f"\n[{self.checks_total}] {description}...", end=" ")
        
        try:
            result = func()
            if result:
                print("? 通过")
                self.checks_passed += 1
                return True
            else:
                print("? 失败")
                return False
        except Exception as e:
            print(f"? 错误: {str(e)}")
            self.errors.append(f"{description}: {str(e)}")
            return False
    
    def validate_python_environment(self):
        """检查Python环境"""
        version = sys.version_info
        if version.major >= 3 and version.minor >= 7:
            print(f"  → Python版本: {sys.version.split()[0]}")
            return True
        return False
    
    def validate_dependencies(self):
        """检查Python依赖包"""
        required_packages = ['numpy', 'pandas', 'matplotlib', 'pymoo']
        missing = []
        
        for package in required_packages:
            try:
                __import__(package)
                print(f"  → {package}: 已安装")
            except ImportError:
                missing.append(package)
                print(f"  → {package}: 未安装")
        
        if missing:
            print(f"\n  缺少包: {', '.join(missing)}")
            print(f"  安装命令: pip install {' '.join(missing)}")
            return False
        
        return True
    
    def validate_files(self):
        """检查必要文件"""
        required_files = [
            '支撑辊曲线平移变化.py',
            'NSGA3_optimization.py',
            'Roll.cpp',
            'config_nsga3.ini'
        ]
        
        for file in required_files:
            path = os.path.join(self.project_dir, file)
            exists = os.path.exists(path)
            status = "?" if exists else "?"
            print(f"  {status} {file}")
            if not exists:
                return False
        
        return True
    
    def test_curve_script(self):
        """测试曲线处理脚本"""
        script_path = os.path.join(self.project_dir, '支撑辊曲线平移变化.py')
        
        try:
            result = subprocess.run(
                [sys.executable, script_path],
                capture_output=True,
                text=True,
                timeout=30,
                encoding='utf-8'
            )
            
            if result.returncode == 0:
                # 检查输出中是否包含系数
                if 'c1' in result.stdout and 'c6' in result.stdout:
                    print("  → 脚本输出正常，包含所需系数")
                    return True
                else:
                    print("  → 脚本输出异常，未找到系数")
                    return False
            else:
                print(f"  → 脚本执行失败: {result.stderr[:100]}")
                return False
        
        except subprocess.TimeoutExpired:
            print("  → 脚本执行超时")
            return False
        except Exception as e:
            print(f"  → 执行出错: {str(e)}")
            return False
    
    def test_roll_cpp_backup(self):
        """测试Roll.cpp备份"""
        roll_cpp = os.path.join(self.project_dir, 'Roll.cpp')
        backup = os.path.join(self.project_dir, 'Roll.cpp.backup')
        
        if not os.path.exists(backup):
            import shutil
            shutil.copy(roll_cpp, backup)
            print("  → 已创建备份: Roll.cpp.backup")
        else:
            print("  → 备份已存在: Roll.cpp.backup")
        
        return True
    
    def test_result_directory(self):
        """检查结果目录"""
        result_dir = os.path.join(self.project_dir, '1.Result')
        
        if not os.path.exists(result_dir):
            os.makedirs(result_dir)
            print(f"  → 已创建目录: {result_dir}")
        else:
            print(f"  → 目录已存在: {result_dir}")
        
        # 检查是否有权限写入
        test_file = os.path.join(result_dir, 'test_write.tmp')
        try:
            with open(test_file, 'w') as f:
                f.write('test')
            os.remove(test_file)
            print("  → 写入权限: 正常")
            return True
        except Exception as e:
            print(f"  → 写入权限: 失败 ({str(e)})")
            return False
    
    def test_cpp_executable(self):
        """检查C++可执行文件"""
        # 尝试多个可能的路径（包括上级目录）
        possible_paths = [
            # 当前目录下
            os.path.join(self.project_dir, 'x64', 'Release', 'ShapeModel_tandem_test.exe'),
            os.path.join(self.project_dir, 'x64', 'Debug', 'ShapeModel_tandem_test.exe'),
            os.path.join(self.project_dir, 'Debug', 'ShapeModel_tandem_test.exe'),
            os.path.join(self.project_dir, 'Release', 'ShapeModel_tandem_test.exe'),
            # 上级目录（ShapeModel/x64/Release）
            os.path.join(os.path.dirname(self.project_dir), 'x64', 'Release', 'ShapeModel_tandem_test.exe'),
            os.path.join(os.path.dirname(self.project_dir), 'x64', 'Debug', 'ShapeModel_tandem_test.exe'),
        ]
        
        found_exe = None
        for exe_path in possible_paths:
            if os.path.exists(exe_path):
                found_exe = exe_path
                break
        
        if not found_exe:
            print(f"  ✗ 未找到可执行文件，尝试的路径:")
            for path in possible_paths:
                print(f"      - {path}")
            print("  → 请先编译C++项目（使用 x64/Release 配置）")
            return False
        else:
            print(f"  ✓ 找到: {found_exe}")
            # 检查文件大小
            size = os.path.getsize(found_exe)
            print(f"  → 文件大小: {size/1024/1024:.2f} MB")
            return True
    
    def simulate_single_evaluation(self):
        """模拟单次评估（最重要的测试）"""
        print("\n  正在模拟完整评估流程...")
        
        # 测试参数
        test_params = {
            'val_a2': -2.54296e-07,
            'val_a4': 4.5e-13,
            'val_a6': -7.84816e-19,
            'val_lambda': 0.5
        }
        
        print(f"  → 测试参数: {test_params}")
        
        try:
            # 步骤1: 修改曲线脚本
            print("  → 步骤1: 修改曲线脚本参数...")
            temp_script = self._create_temp_curve_script(test_params)
            if not temp_script:
                return False
            
            # 步骤2: 运行曲线脚本
            print("  → 步骤2: 运行曲线脚本...")
            coeffs = self._run_temp_curve_script(temp_script)
            if not coeffs:
                return False
            
            print(f"  → g4系数: c1={coeffs['g4']['c1']:.2E}, c6={coeffs['g4']['c6']:.2E}")
            print(f"  → g5系数: c1={coeffs['g5']['c1']:.2E}, c6={coeffs['g5']['c6']:.2E}")
            
            # 步骤3: 模拟Roll.cpp修改（不实际修改）
            print("  → 步骤3: 验证Roll.cpp可修改...")
            roll_cpp = os.path.join(self.project_dir, 'Roll.cpp')
            
            # 尝试多种编码方式读取
            content = None
            for encoding in ['utf-8', 'gbk', 'gb2312', 'latin-1']:
                try:
                    with open(roll_cpp, 'r', encoding=encoding) as f:
                        content = f.read()
                    print(f"  → 成功使用 {encoding} 编码读取 Roll.cpp")
                    break
                except UnicodeDecodeError:
                    continue
            
            if content is None:
                print("  ✗ 无法读取Roll.cpp（尝试了多种编码）")
                return False
            
            if 'pDim_Br_up->Contour.A[1]' in content:
                print("  → Roll.cpp结构正确，包含需要修改的系数位置")
            else:
                print("  → 警告: Roll.cpp结构可能不匹配")
            
            # 清理临时文件
            if os.path.exists(temp_script):
                os.remove(temp_script)
            
            print("  ✓ 模拟评估流程完成")
            return True
        
        except Exception as e:
            print(f"  ✗ 模拟评估失败: {str(e)}")
            import traceback
            traceback.print_exc()
            return False
    
    def _create_temp_curve_script(self, params):
        """创建临时曲线脚本"""
        script_path = os.path.join(self.project_dir, '支撑辊曲线平移变化.py')
        temp_path = os.path.join(self.project_dir, 'test_curve_temp.py')
        
        with open(script_path, 'r', encoding='utf-8') as f:
            content = f.read()
        
        # 替换参数
        content = content.replace('val_a2 = -1.54296e-07', f'val_a2 = {params["val_a2"]:.6E}')
        content = content.replace('val_a4 = 4.00000e-13', f'val_a4 = {params["val_a4"]:.6E}')
        content = content.replace('val_a6 = -8.54816e-19', f'val_a6 = {params["val_a6"]:.6E}')
        content = content.replace('val_lambda = 0.712', f'val_lambda = {params["val_lambda"]:.6f}')
        content = content.replace('plt.show()', '# plt.show()')
        
        with open(temp_path, 'w', encoding='utf-8') as f:
            f.write(content)
        
        return temp_path
    
    def _run_temp_curve_script(self, script_path):
        """运行临时曲线脚本"""
        result = subprocess.run(
            [sys.executable, script_path],
            capture_output=True,
            text=True,
            timeout=30,
            encoding='utf-8'
        )
        
        if result.returncode != 0:
            return None
        
        # 解析输出
        output = result.stdout
        coeffs = {'g4': {}, 'g5': {}}
        current_section = None
        
        for line in output.split('\n'):
            line = line.strip()
            
            if '[g4(x)' in line:
                current_section = 'g4'
                continue
            elif '[g5(x)' in line:
                current_section = 'g5'
                continue
            
            # 跳过公式行和分隔线
            if '公式形式:' in line or '---' in line or 'y =' in line:
                continue
            
            # 解析系数行
            if current_section and 'c' in line and '=' in line:
                try:
                    parts = line.split('=')
                    if len(parts) == 2:
                        coeff_name = parts[0].strip()
                        coeff_str = parts[1].strip()
                        
                        # 跳过包含公式的行
                        if '(' in coeff_str or 'x' in coeff_str or '*' in coeff_str:
                            continue
                        
                        # 转换为浮点数
                        coeff_value = float(coeff_str.replace('E', 'e'))
                        coeffs[current_section][coeff_name] = coeff_value
                except (ValueError, IndexError):
                    # 跳过无法解析的行
                    continue
        
        return coeffs if coeffs['g4'] and coeffs['g5'] else None
    
    def generate_report(self):
        """生成检查报告"""
        print("\n" + "="*60)
        print("  系统验证报告")
        print("="*60)
        print(f"\n通过检查: {self.checks_passed}/{self.checks_total}")
        
        if self.errors:
            print("\n错误列表:")
            for i, error in enumerate(self.errors, 1):
                print(f"  {i}. {error}")
        
        if self.checks_passed == self.checks_total:
            print("\n? 系统验证通过，可以开始优化！")
            print("\n建议:")
            print("  1. 运行 run_optimization.bat 启动优化")
            print("  2. 或直接运行: python NSGA3_optimization.py")
            return True
        else:
            print("\n? 系统验证未通过，请修复上述问题")
            print("\n建议:")
            print("  1. 检查Python依赖包是否完整安装")
            print("  2. 确认所有必要文件存在")
            print("  3. 验证C++项目已成功编译")
            return False


def main():
    """主函数"""
    print("="*60)
    print(" NSGA-III 优化系统 - 预检查和测试")
    print("="*60)
    print(f"\n检查时间: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    
    validator = SystemValidator()
    
    # 执行所有检查
    validator.check("检查Python环境", validator.validate_python_environment)
    validator.check("检查Python依赖包", validator.validate_dependencies)
    validator.check("检查必要文件", validator.validate_files)
    validator.check("测试曲线处理脚本", validator.test_curve_script)
    validator.check("测试Roll.cpp备份", validator.test_roll_cpp_backup)
    validator.check("检查结果目录", validator.test_result_directory)
    validator.check("检查C++可执行文件", validator.test_cpp_executable)
    validator.check("模拟完整评估流程", validator.simulate_single_evaluation)
    
    # 生成报告
    success = validator.generate_report()
    
    # 保存报告
    report_file = os.path.join(validator.project_dir, 'system_validation_report.txt')
    with open(report_file, 'w', encoding='utf-8') as f:
        f.write(f"系统验证报告\n")
        f.write(f"生成时间: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n\n")
        f.write(f"通过检查: {validator.checks_passed}/{validator.checks_total}\n")
        if validator.errors:
            f.write(f"\n错误列表:\n")
            for error in validator.errors:
                f.write(f"  - {error}\n")
    
    print(f"\n报告已保存: {report_file}")
    
    return 0 if success else 1


if __name__ == "__main__":
    sys.exit(main())
