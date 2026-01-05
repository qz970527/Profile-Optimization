// BasicDefine.hpp

#ifndef __k_BASICDEFINE_HPP__
#define __k_BASICDEFINE_HPP__

#define	FM_STD_NUM			7

enum roll_type
{	
	WORKROLL			= 0,					// 工作辊
	BACKUPROLL			= 1						// 支撑辊
};

// 弯辊力
#define WR_BALANCE_BENDING		1600		// [ kN ]	工作辊双侧平衡力总和
#define WR_MAX_BENDING			3800		// [ kN ]	双侧最大弯辊力
#define WR_MIN_BENDING			100			// [ kN ]	双侧最大弯辊力

const double SHIFT_STROKE = 150.0;				// [ mm ] 窜辊极限行程

// 单位转换
//const double m_to_mm	= 1000.0;
//const double mm_to_m	= 0.001;
//const double m_to_um	= 1.0e6;
//const double um_to_m	= 1.0e-6;
//const double mm_to_um	= 1000.0;
//const double um_to_mm	= 0.001;
//const double N_to_kN	= 0.001;
//const double kN_to_N	= 1000.0;
const double Pa_to_GPa	= 1.0e-9;			// Pa to GPa
//const double GPa_to_Pa	= 1.0e9;
//const double Pa_to_MPa	= 1.0e-6;			// Pa to MPa
//const double MPa_to_Pa	= 1.0e6;

// 换辊时初始化
// 标准单位制
class cRollMat
{
public:
	int		MatType;					// 轧辊材质代码

	double	Rho;						// [ Kg/m^3 ]	密度 density
	double	K;							// [ W/(m*K)]	轧辊热传导系数
	double	Cp;							// [J/(Kg*K)]	比热容
	double	E;							// [   Pa   ]	弹性模量
	double	Nu;							// [ ------ ]	泊松比
	double	Alpha;						// [ ------ ]	线性热膨胀系数
public:
	//int SetRollMat(int roll_mat_tpye);
};

typedef struct tagRollProfile
{
	int Type;								// 辊形标识	// work roll,   0: Con,	1: MVC,  2: CVC3, 3: CVC5
	// backup roll, 0: Con, 1: VCR,  2: Con+, 3: VCR+
	double	A[10];							// 辊形系数 y = A[0] + A[1]*x + A[2]*x^2 + A[3]*x^3 + ... + A[n-1]*x^(n-1), x = [0, Lwr]
	union									// 参数列表
	{
		struct
		{
			double	crown;			
		}Con;
		struct
		{
			int		order;					// [ -- ]	多形式辊形阶数
			double	crown_neg;				// [ mm ]	等效辊凸度	[0] equivalent roll crown at negative shift limit
			double	crown_pos;				// [ mm ]	等效辊凸度	[1] equivalent roll crown at positive shift limit
		}VC;
		struct
		{
			int		order;					// [ -- ]	多形式辊形阶数
		}VCR;
	}Prof;
} ROLL_PROF;

// 换辊时，数据结构
// 单位为mm
class cRollDim
{
public:
	bool	FlgChange;					// TRUE, change, FALSE, not change
	int		ID_Std;						// stand number [1, FM_STD_NUM]
	roll_type		FlagRoll;					// WORKROLL or BACKUPROLL
	int		MatType;					// roll material type

	double	DiaBody;					// [mm] 辊身直径
	double	DiaNeck;					// [mm] 辊颈直径
	double	LenBody;					// [mm] 辊身长度
	double	LenNeck;					// [mm] 辊颈长度(单侧)
	double	LenForce;					// [mm] 压下力(Br)/弯辊力(Wr)作用位置之间的距离

	ROLL_PROF	Contour;

	int	SetContour()
	{
		return 0;
	}
};

#endif