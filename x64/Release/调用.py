"""
带钢宽度批量计算的脚本
自动调用 C++ exe 程序计算不同带钢宽度的辊系轧件参数
"""

import subprocess
import os
import shutil
from datetime import datetime

# 配置参数
EXE_PATH = r".\ShapeModel_tandem_test.exe"  # C++ 程序路径
CONFIG_FILE = "config_width.txt"
RESULT_BASE_DIR = r".\1.Result"
BACKUP_DIR = r".\ResultsBackup"

# 要计算的带钢宽度列表（米）
STRIP_WIDTHS = [1.3, 1.4, 1.5, 1.6]


def create_config_file(width_value):
    """创建配置文件，写入所有机架的带钢宽度"""
    with open(CONFIG_FILE, 'w') as f:
        # 7个机架都使用相同宽度
        for _ in range(7):
            f.write(f"{width_value}\n")
    print(f"✓ 已创建配置文件: 带钢宽度 = {width_value}m")


def backup_results(width_value):
    """备份当前宽度的计算结果"""
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backup_path = os.path.join(BACKUP_DIR, f"Width_{width_value}m_{timestamp}")

    if os.path.exists(RESULT_BASE_DIR):
        os.makedirs(BACKUP_DIR, exist_ok=True)
        shutil.copytree(RESULT_BASE_DIR, backup_path)
        print(f"✓ 结果已备份至: {backup_path}")
    else:
        print(f"⚠ 未找到结果目录: {RESULT_BASE_DIR}")


def run_calculation(width_value):
    """运行一次计算"""
    print(f"\n{'=' * 60}")
    print(f"开始计算带钢宽度: {width_value}m")
    print(f"{'=' * 60}")

    # 创建配置文件
    create_config_file(width_value)

    # 调用 C++ 程序（传递参数以避免 system("pause")）
    try:
        result = subprocess.run(
            [EXE_PATH, "batch"],  # 传递参数避免暂停
            check=True,
            capture_output=True,
            text=True,
            encoding='utf-8',
            errors='ignore'
        )

        print("程序输出:")
        print(result.stdout)

        if result.stderr:
            print("错误信息:")
            print(result.stderr)

    except subprocess.CalledProcessError as e:
        print(f"✗ 计算失败: {e}")
        return False
    except FileNotFoundError:
        print(f"✗ 未找到可执行文件: {EXE_PATH}")
        return False

    # 备份结果
    backup_results(width_value)

    return True


def main():
    """主函数"""
    print("=" * 60)
    print("带钢宽度批量计算工具")
    print("=" * 60)
    print(f"计算宽度列表: {STRIP_WIDTHS}")
    print(f"共 {len(STRIP_WIDTHS)} 个工况\n")

    # 检查 exe 文件
    if not os.path.exists(EXE_PATH):
        print(f"✗ 错误: 未找到可执行文件 {EXE_PATH}")
        return

    success_count = 0
    start_time = datetime.now()

    # 批量计算
    for i, width in enumerate(STRIP_WIDTHS, 1):
        print(f"\n[{i}/{len(STRIP_WIDTHS)}] 处理宽度: {width}m")
        if run_calculation(width):
            success_count += 1
        print(f"进度: {i}/{len(STRIP_WIDTHS)} 完成")

    # 总结
    end_time = datetime.now()
    duration = (end_time - start_time).total_seconds()

    print("\n" + "=" * 60)
    print("计算完成!")
    print(f"成功: {success_count}/{len(STRIP_WIDTHS)}")
    print(f"总耗时: {duration:.2f} 秒")
    print(f"结果保存在: {BACKUP_DIR}")
    print("=" * 60)


if __name__ == "__main__":
    main()