import numpy as np
import matplotlib
matplotlib.use('TkAgg')  # 或者使用 'Qt5Agg'，前提是你安装了 PyQt5
import matplotlib.pyplot as plt


# ==========================================
# 1. 核心参数输入 (User Input)
# ==========================================
val_a2 = -1.54296e-07
val_a4 = 4.00000e-13
val_a6 = -8.54816e-19
val_lambda = 0.712

# g2(x) 固定系数
b1 = 3.99484e-04
b2 = 2.66667e-08
b3 = -5.69547e-10
b4 = 0.0
b6 = 0.0


# ==========================================
# 2. 计算 g3(x) 系数 (理论计算)
#    形式: c1x + c2x^2 + c3x^3 + c4x^4 + c6x^6
# ==========================================
def calc_g3_coeffs(a2, a4, a6, lam):
    # 根据公式 (4-3) g3 = g1 + lambda*g2
    c0 = 0.0
    c1 = lam * b1
    c2 = a2 + lam * b2
    c3 = lam * b3
    c4 = a4  # g2没有4次项
    c5 = 0.0  # 理论上g1和g2都没有5次项
    c6 = a6  # g2没有6次项

    # 返回字典方便后续调用，key为幂次
    return {0: c0, 1: c1, 2: c2, 3: c3, 4: c4, 5: c5, 6: c6}


g3_coeffs_dict = calc_g3_coeffs(val_a2, val_a4, val_a6, val_lambda)

# 生成 g3 数据点
x_g3 = np.arange(-1025, 1026, 10)
# 手动利用系数计算y值，确保精确
y_g3 = (g3_coeffs_dict[1] * x_g3 +
        g3_coeffs_dict[2] * x_g3 ** 2 +
        g3_coeffs_dict[3] * x_g3 ** 3 +
        g3_coeffs_dict[4] * x_g3 ** 4 +
        g3_coeffs_dict[5] * x_g3 ** 5 +
        g3_coeffs_dict[6] * x_g3 ** 6)

# ==========================================
# 3. 处理 g4(x) (平移 + 拟合)
#    形式: c1x + ... + c6x^6 (含x^5)
# ==========================================
x_g4 = x_g3 + 1025  # 平移x
y_g4_data = y_g3 - y_g3[0]  # 平移y，确保从0开始

# 使用6次多项式拟合
p_g4 = np.polyfit(x_g4, y_g4_data, 6)
# p_g4 数组顺序是 [c6, c5, c4, c3, c2, c1, c0]

# 强制修正：去除拟合产生的微小常数项，确保过原点
intercept_g4 = p_g4[-1]
p_g4[-1] = 0.0  # 强制 c0 = 0

# 生成拟合曲线 (减去截距误差)
y_g4_fit = np.polyval(p_g4, x_g4)
# 注意：实际上 polyval(p_g4) 已经是 0 了，因为我们把系数置0了，
# 但为了拟合精度最佳，通常我们认为 y_fit = polyval(raw_p) - intercept
# 这里为了系数输出和图形完全一致，直接用修改后的系数计算即可。

# ==========================================
# 4. 处理 g5(x) (翻转 + 倒序 + 拟合)
#    形式: c1x + ... + c6x^6 (含x^5)
# ==========================================
y_g5_temp = -y_g4_data  # 1. 翻转
y_g5_data = y_g5_temp[::-1]  # 2. 倒序
y_g5_data = y_g5_data - y_g5_data[0]  # 3. 再次归零 (确保起点为0)

# 6次多项式拟合
p_g5 = np.polyfit(x_g4, y_g5_data, 6)

# 强制修正 c0 = 0
p_g5[-1] = 0.0
y_g5_fit = np.polyval(p_g5, x_g4)


# ==========================================
# 5. 格式化输出函数
# ==========================================
def print_formatted(title, c_dict=None, c_array=None):
    print(f"[{title}]")
    print(f"公式形式: y = c1*x + c2*x^2 + c3*x^3 + c4*x^4 + c5*x^5 + c6*x^6")

    # 提取系数
    if c_dict:
        c1, c2, c3 = c_dict[1], c_dict[2], c_dict[3]
        c4, c5, c6 = c_dict[4], c_dict[5], c_dict[6]
    else:
        # polyfit array is [c6, c5, c4, c3, c2, c1, c0]
        c6, c5, c4 = c_array[0], c_array[1], c_array[2]
        c3, c2, c1 = c_array[3], c_array[4], c_array[5]

    print(f"c1 = {c1:.6E}")
    print(f"c2 = {c2:.6E}")
    print(f"c3 = {c3:.6E}")
    print(f"c4 = {c4:.6E}")
    if abs(c5) < 1e-20:
        print(f"c5 = 0.000000E+00 (无5次项)")
    else:
        print(f"c5 = {c5:.6E}")
    print(f"c6 = {c6:.6E}")
    print("-" * 30)


# ==========================================
# 6. 执行输出
# ==========================================
print("=" * 40)
print(f"计算参数: λ={val_lambda}, a2={val_a2}, a4={val_a4}, a6={val_a6}")
print("=" * 40)

print_formatted("g3(x) - 理论计算 (原点在中心)", c_dict=g3_coeffs_dict)
print_formatted("g4(x) - 拟合系数 (原点在左侧)", c_array=p_g4)
print_formatted("g5(x) - 拟合系数 (翻转并调头)", c_array=p_g5)

# ==========================================
# 7. 绘图验证
# ==========================================
plt.figure(figsize=(15, 5))

# Plot g3
plt.subplot(1, 3, 1)
plt.plot(x_g3, y_g3, 'b-', label='g3(x) Calc')
plt.title("g3(x)\nRange: -1025~1025")
plt.grid(True)
plt.legend()

# Plot g4
plt.subplot(1, 3, 2)
plt.plot(x_g4, y_g4_data, 'k', alpha=0.3, linewidth=3, label='Data')
plt.plot(x_g4, y_g4_fit, 'g--', linewidth=1.5, label='Fit (Order 6)')
plt.title("g4(x)\nStart from 0, Order 6 Fit")
plt.grid(True)
plt.legend()

# Plot g5
plt.subplot(1, 3, 3)
plt.plot(x_g4, y_g5_data, 'k', alpha=0.3, linewidth=3, label='Data')
plt.plot(x_g4, y_g5_fit, 'r--', linewidth=1.5, label='Fit (Order 6)')
plt.title("g5(x)\nFlipped, Start from 0")
plt.grid(True)
plt.legend()

plt.tight_layout()
plt.show()