//********************************************************************//
//	RollPart.cpp
//	Coding by: Guo LanTian,	2022.05.10
//	Rev 1.0
//********************************************************************//
#include "stdafx.h"
#include "StripModel.h"
#include "Constants.h"


////////////////////////////////////////////////////////////////////
//					设置计算参数
////////////////////////////////////////////////////////////////////


// 设置辊系的材料特性、尺寸参数
// (注:这些参数在换辊周期内可认为是不变的)
int CStripModel::SetCstPara(cRollMat	*pMat_Br_up,
	cRollMat	*pMat_Wr_up,
	cRollDim	*pDim_Br_up,
	cRollDim	*pDim_Wr_up,
	cRollMat	*pMat_Br_dn,
	cRollMat	*pMat_Wr_dn,
	cRollDim	*pDim_Br_dn,
	cRollDim	*pDim_Wr_dn)
{
	m_E_Br = pMat_Br_up->E * Pa_to_GPa;				// [  GPa   ]	弹性模量
	m_E_Wr = pMat_Wr_up->E * Pa_to_GPa;				// [  GPa   ]	弹性模量
	m_Nu_Br = pMat_Br_up->Nu;							// [ ------ ]	泊松比
	m_Nu_Wr = pMat_Wr_up->Nu;							// [ ------ ]	泊松比

	m_DiaBr = pDim_Br_up->DiaBody;						//[mm] 支持辊直径
	m_DiaWr = pDim_Wr_up->DiaBody;						//[mm] 工作辊直径

	m_LenBr = pDim_Br_up->LenBody;						//[mm] 支持辊长度
	m_LenWr = pDim_Wr_up->LenBody;						//[mm] 工作辊长度
	m_LFrcDwn = pDim_Br_up->LenForce;					//[mm] 压下力作用位置之间的距离
	m_LFrcBnd = pDim_Wr_up->LenForce;					//[mm] 弯辊力作用位置之间的距离

	m_Contour_br_up = pDim_Br_up->Contour;
	m_Contour_wr_up = pDim_Wr_up->Contour;
	m_Contour_br_dn = pDim_Br_dn->Contour;
	m_Contour_wr_dn = pDim_Wr_dn->Contour;

	// 等效参数，赫兹接触时使用
	m_Ee = m_E_Wr * m_E_Br / (m_E_Wr + m_E_Br);
	m_De = m_DiaWr * m_DiaBr / (m_DiaWr + m_DiaBr);
	m_CB = (1.0 - m_Nu_Br * m_Nu_Br) / (PI * m_E_Br);
	m_CW = (1.0 - m_Nu_Wr * m_Nu_Wr) / (PI * m_E_Wr);


	double Aw, Ab, Iw, Ib, Gw, Gb;

	// 截面积 （cross-sectional area ）
	Aw = 0.25 * PI * m_DiaWr * m_DiaWr;
	Ab = 0.25 * PI * m_DiaBr * m_DiaBr;

	// 截面对形心轴的贯性矩 （Second moment of area ）
	Iw = PI * m_DiaWr * m_DiaWr * m_DiaWr * m_DiaWr / 64.0;
	Ib = PI * m_DiaBr * m_DiaBr * m_DiaBr * m_DiaBr / 64.0;

	// 切变模量
	Gw = 0.5 * m_E_Wr / (1.0 + m_Nu_Wr);
	Gb = 0.5 * m_E_Br / (1.0 + m_Nu_Br);

	// 抗弯刚度 （flexural rigidity）
	m_Kf_B = m_E_Br * Ib;
	m_Kf_W = m_E_Wr * Iw;

	// 抗剪刚度 （shear stiffness）
	m_Ks_B = Ab * Gb /CS;
	m_Ks_W = Aw * Gw /CS;


	m_NB = NB_ALL;
	m_NW = NB_ALL;

	//辊系坐标
	double dx = m_LenBr / m_NB;
	x_Roll[0] = -m_LenBr / 2 + dx / 2;
	dx_Roll[0] = m_LenBr / m_NB;
	for (int l = 1; l < m_NB; l++)
	{
		x_Roll[l] = x_Roll[l - 1] + dx;
		dx_Roll[l] = m_LenBr / m_NB;
	}

	///////////////////////////////////////////////////////
	// grind contour
	int i;
	double x;
	dx = m_LenBr / m_NB;
	for (i = 0; i <= m_NB; i++)
	{
		x = i * dx;
		m_Prof_BrGrd_UP[i] = m_Contour_br_up.A[0];
		for (int j = 1; j <= m_Contour_br_up.Prof.VCR.order; j++)
		{
			m_Prof_BrGrd_UP[i] += m_Contour_br_up.A[j] * pow(x, j);
		}
	}

	for (i = 0; i <= m_NB; i++)
	{
		x = i * dx;
		m_Prof_BrGrd_DN[i] = m_Contour_br_dn.A[0];
		for (int j = 1; j <= m_Contour_br_dn.Prof.VCR.order; j++)
		{
			m_Prof_BrGrd_DN[i] += m_Contour_br_dn.A[j] * pow(x, j);
		}
	}

	//cout << m_Contour_wr.Prof.VC.order << endl;

	dx = m_LenWr / m_NB;
	for (i = 0; i <= m_NB; i++)
	{
		x = i * dx;
		m_Prof_WrGrd_UP[i] = m_Contour_wr_up.A[0];
		for (int j = 1; j <= m_Contour_wr_up.Prof.VC.order; j++)
		{
			m_Prof_WrGrd_UP[i] += m_Contour_wr_up.A[j] * pow(x, j);
			//cout << "A: " << m_Contour_wr.A[j] << endl;
		}
	}

	for (i = 0; i <= m_NB; i++)
	{
		x = i * dx;
		m_Prof_WrGrd_DN[i] = m_Contour_wr_dn.A[0];
		for (int j = 1; j <= m_Contour_wr_dn.Prof.VC.order; j++)
		{
			m_Prof_WrGrd_DN[i] += m_Contour_wr_dn.A[j] * pow(x, j);
			//cout << "A: " << m_Contour_wr.A[j] << endl;
		}
	}

#ifdef MESSAGE_OUT_CALCULATE
	ofstream fCurve("D:\\Sim\\Log\\Grind.csv");
	fCurve << "i, Br, Wr" << endl;
	for (i = 0; i <= m_NB; i++)
	{
		fCurve << i << ","
			<< m_Prof_BrGrd[i] << ","
			<< m_Prof_WrGrd[i] << endl;
	}
	fCurve.close();
#endif
	return 0;
}


// 设置工作辊及支撑辊的磨损、热胀辊形. 生成全辊综合辊形
// 注: 磨损为负值、热膨胀为正值
// 注: 上述辊形分布在各自的辊长范围, 函数内部进行相应的插值转化
int CStripModel::SetWTProf(int		Nwear_Br, double*	WearBr_UP, double*	WearBr_DN,				// [mm] 支撑辊磨损点数目与磨损量(半径)
	int		Nwear_Wr, double*	WearWr_UP, double*	WearWr_DN,				// [mm] 工作辊磨损点数目与磨损量(半径)
	int		Ntexp_Br, double*	TExpBr_UP, double*	TExpBr_DN,				// [mm] 支撑辊热胀点数目与热胀量(半径)
	int		Ntexp_Wr, double*	TExpWr_UP, double * TExpWr_DN				// [mm] 工作辊热胀点数目与热胀量(半径)
)
{
	int i, nl, nr;
	double x, dx, dx_in;

	// 1. backup roll
	// grind
	dx = m_LenBr / m_NB;
	for (i = 0; i <= m_NB; i++)
	{
		m_Prof_BrAll_UP[i] = m_Prof_BrGrd_UP[i];
		m_Prof_BrAll_DN[i] = m_Prof_BrGrd_DN[i];
	}

	// wear
	dx_in = m_LenBr / (Nwear_Br - 1);
	for (i = 0; i <= m_NB; i++)
	{
		x = i * dx;
		nl = int(x / dx_in);
		nr = nl + 1;
		if (nr > m_NB)
			nr = nl;
		m_Prof_BrAll_UP[i] += interpolate(nl*dx_in, nr*dx_in, WearBr_UP[nl], WearBr_UP[nr], x);
		m_Prof_BrAll_DN[i] += interpolate(nl*dx_in, nr*dx_in, WearBr_DN[nl], WearBr_DN[nr], x);
	}

	// expansion
	dx_in = m_LenBr / (Ntexp_Br - 1);
	for (i = 0; i <= m_NB; i++)
	{
		x = i * dx;
		nl = int(x / dx_in);
		nr = nl + 1;
		if (nr > m_NB)
			nr = nl;
		m_Prof_BrAll_UP[i] += interpolate(nl*dx_in, nr*dx_in, TExpBr_UP[nl], TExpBr_UP[nr], x);
		m_Prof_BrAll_DN[i] += interpolate(nl*dx_in, nr*dx_in, TExpBr_DN[nl], TExpBr_DN[nr], x);
	}


	// 2. work roll
	dx = m_LenWr / m_NB;
	for (i = 0; i <= m_NB; i++)
	{
		m_Prof_WrAll_UP[i] = m_Prof_WrGrd_UP[i];
		m_Prof_WrAll_DN[i] = m_Prof_WrGrd_DN[i];
	}

	dx_in = m_LenWr / (Nwear_Wr - 1);
	for (i = 0; i <= m_NB; i++)
	{
		x = i * dx;
		nl = int(x / dx_in);
		nr = nl + 1;
		if (nr > m_NB)
			nr = nl;
		m_Prof_WrAll_UP[i] += interpolate(nl*dx_in, nr*dx_in, WearWr_UP[nl], WearWr_UP[nr], x);
		m_Prof_WrAll_DN[i] += interpolate(nl*dx_in, nr*dx_in, WearWr_DN[nl], WearWr_DN[nr], x);
	}

	dx_in = m_LenWr / (Ntexp_Wr - 1);
	for (i = 0; i <= m_NB; i++)
	{
		x = i * dx;
		nl = int(x / dx_in);
		nr = nl + 1;
		if (nr > m_NB)
			nr = nl;
		m_Prof_WrAll_UP[i] += interpolate(nl*dx_in, nr*dx_in, TExpWr_UP[nl], TExpWr_UP[nr], x);
		m_Prof_WrAll_DN[i] += interpolate(nl*dx_in, nr*dx_in, TExpWr_DN[nl], TExpWr_DN[nr], x);
	}

#ifdef MESSAGE_OUT_CALCULATE
	ofstream fCurve("D:\\Sim\\Log\\Curves.csv");
	fCurve << "i, BrProf, WrProf" << endl;
	for (i = 0; i <= m_NB; i++)
	{
		fCurve << i << ","
			<< m_Prof_BrAll[i] << ","
			<< m_Prof_WrAll[i] << endl;
	}
	fCurve.close();
#endif

	return 0;
}


int CStripModel::MapRollProfile()
{
	register int i;
	double Lx_UP, Lx_DN;
	int nl_UP, nr_UP, nl_DN, nr_DN;
	

	double Lout_UP = 0.5*(m_LenWr - m_LenBr) - shiftPos * 1e3;	//左侧工作辊伸出支撑辊部分的长度（上辊OS为左侧）mm
	double Lout_DN = 0.5*(m_LenWr - m_LenBr) + shiftPos * 1e3;	//左侧工作辊伸出支撑辊部分的长度（上辊OS为左侧）mm
	//double LoutS = 0.5*(m_LenWr - stripWidth * 1e3) - shiftPos * 1e3;	//左侧工作辊伸出带钢部分的长度（上辊OS为左侧）mm
	//BR
	double dx_Br = m_LenBr / m_NB;
	for (i = 0; i < m_NB; i++)
	{
		m_Prof_Br_UP[i] = (m_Prof_BrAll_UP[i] + m_Prof_BrAll_UP[i + 1]) / 2;
		m_Prof_Br_DN[i] = (m_Prof_BrAll_DN[i] + m_Prof_BrAll_DN[i + 1]) / 2;
	}
	//WR_R
	double dx_Wr = m_LenWr / m_NB;
	for (i = 0; i < m_NB; i++)
	{
		
		Lx_UP = x_Roll[i] + Lout_UP + m_LenBr/2;
		nl_UP = int(Lx_UP / dx_Wr);
		nr_UP = nl_UP + 1;
		if (nr_UP > m_NB)
			nr_UP = nl_UP;
		m_Prof_Wr_R_UP[i] = interpolate(nl_UP*dx_Wr, nr_UP*dx_Wr, m_Prof_WrAll_UP[nl_UP], m_Prof_WrAll_UP[nr_UP], Lx_UP);

		Lx_DN = x_Roll[i] + Lout_DN + m_LenBr / 2;
		nl_DN = int(Lx_DN / dx_Wr);
		nr_DN = nl_DN + 1;
		if (nr_DN > m_NB)
			nr_DN = nl_DN;
		m_Prof_Wr_R_DN[i] = interpolate(nl_DN*dx_Wr, nr_DN*dx_Wr, m_Prof_WrAll_DN[nl_DN], m_Prof_WrAll_DN[nr_DN], Lx_DN);
		//m_Prof_Br[i] = m_Prof_Wr_R[i];
	}
	
	Lx_UP = Lout_UP + m_LenBr / 2;
	nl_UP = int(Lx_UP / dx_Wr);
	nr_UP = nl_UP + 1;
	if (nr_UP > m_NB)
		nr_UP = nl_UP;
	m_Prof_Wr_R_UP_0 = interpolate(nl_UP*dx_Wr, nr_UP*dx_Wr, m_Prof_WrAll_UP[nl_UP], m_Prof_WrAll_UP[nr_UP], Lx_UP);

	Lx_DN = Lout_DN + m_LenBr / 2;
	nl_DN = int(Lx_DN / dx_Wr);
	nr_DN = nl_DN + 1;
	if (nr_DN > m_NB)
		nr_DN = nl_DN;
	m_Prof_Wr_R_DN_0 = interpolate(nl_DN*dx_Wr, nr_DN*dx_Wr, m_Prof_WrAll_DN[nl_DN], m_Prof_WrAll_DN[nr_DN], Lx_DN);

#ifdef MESSAGE_OUT_CALCULATE
	ofstream fCurve("Curves_Mapped.csv");
	fCurve << "x, BrProf, WrProf" << endl;
	for (i = 0; i <= m_NB; i++)
	{
		fCurve << m_x[i] << ","
			<< m_Prof_Br[i] << ","
			<< m_Prof_Wr[i] << endl;
	}
	fCurve.close();
#endif

	return 0;
}


// 获取带钢宽度范围内凸度值（C40）以及四次凸度和边降 注：辊缝关于轧制中心线对称
int CStripModel::GetCrown(double *Cg2, double *Cg4, double *ED,	double *wdge)
{
	double Gap_C, Gap_E, Gap_Q, Gap_S;
	double Lx,Ly;
	int nl1, nr1, nl2, nr2;

	Lx = -0.5*stripWidth + 0.04;//m
	Ly = 0.5*stripWidth - 0.04;//m
	register int i;
	for (i = 0; i < 2 * NoPointsY - 1; i++)
	{
		if (Lx > cY[NoPointsX - 1][i] && Lx <= cY[NoPointsX - 1][i+1])
		{
			nr1 = i + 1;
			nl1 = nr1 - 1;
		}
		if (Ly < cY[NoPointsX - 1][i])
		{
			nr2 = i;
			nl2 = nr2 - 1;
			break;
		}
	}
	Gap_E = (interpolate(cY[NoPointsX - 1][nl1], cY[NoPointsX - 1][nr1],m_Gap[nl1], m_Gap[nr1],Lx)
		+ interpolate(cY[NoPointsX - 1][nl2], cY[NoPointsX - 1][nr2], m_Gap[nl2], m_Gap[nr2], Ly))/2;
	Gap_C = m_Gap[NoPointsY-1];
	*Cg2 = (Gap_C - Gap_E);
	*wdge = interpolate(cY[NoPointsX - 1][nl1], cY[NoPointsX - 1][nr1], m_Gap[nl1], m_Gap[nr1], Lx)
		- interpolate(cY[NoPointsX - 1][nl2], cY[NoPointsX - 1][nr2], m_Gap[nl2], m_Gap[nr2], Ly);

	// 四次凸度：差值最大算法
	Lx = -sqrt(2.0) / 2 * (0.5*stripWidth - 0.04);
	Ly = sqrt(2.0) / 2 * (0.5*stripWidth - 0.04);
	for (i = 0; i < 2 * NoPointsY - 1; i++)
	{
		if (Lx > cY[NoPointsX - 1][i])
		{
			nr1 = i + 1;
			nl1 = nr1 - 1;
		}
		if (Ly < cY[NoPointsX - 1][i])
		{
			nr2 = i;
			nl2 = nr2 - 1;
			break;
		}
	}
	Gap_Q = (interpolate(cY[NoPointsX - 1][nl1], cY[NoPointsX - 1][nr1], m_Gap[nl1], m_Gap[nr1], Lx)
		+ interpolate(cY[NoPointsX - 1][nl2], cY[NoPointsX - 1][nr2], m_Gap[nl2], m_Gap[nr2], Ly))/2;
	*Cg4 = (Gap_Q - 0.5*(Gap_E + Gap_C));

	//边降
	Lx = -0.5*stripWidth;
	Ly = 0.5*stripWidth;
	for (i = 0; i < 2 * NoPointsY - 1; i++)
	{
		if (Lx > cY[NoPointsX - 1][i])
		{
			nr1 = i + 1;
			nl1 = nr1 - 1;
		}
		if (Ly < cY[NoPointsX - 1][i])
		{
			nr2 = i;
			nl2 = nr2 - 1;
			break;
		}
	}
	Gap_S = (interpolate(cY[NoPointsX - 1][nl1], cY[NoPointsX - 1][nr1], m_Gap[nl1], m_Gap[nr1], Lx)
		+ interpolate(cY[NoPointsX - 1][nl2], cY[NoPointsX - 1][nr2], m_Gap[nl2], m_Gap[nr2], Ly))/2;
	*ED = (Gap_E - Gap_S);

	return 0;
}



//辊系变形系数内联函数 注：材料力学系数
double CStripModel::InfFunCof_flex(double xi,		//i坐标,单位mm，不是索引
									double xj,		//j坐标
									double Kf,		//抗弯刚度
									double Ks)		//抗剪刚度
{
	if (xi*xj <= 0)
	{
		return 0;
	}
	else if (xi < 0)
	{
		xi = -xi;
		xj = -xj;
	}
	if (xi < xj)
	{
		return xi * xi*(3 * xj - xi) / Kf / 6 + xi / Ks;
	}
	else
	{
		return xj * xj*(3 * xi - xj) / Kf / 6 + xj / Ks;
	}
}



//压扁系数  注：Fj=dxj*pressureline(j)
double CStripModel::InfFunCof_flat(double xi,double xj,double dxj,double Fj)//mm,mm,mm,KN
{
//判断各个节点的面积，和目标节点的距离等
	double dist = fabs(xi - xj);
	double DeltThk = (thickInMid - thickOutMid)*1e3;//m2mm
	double R1, R2, R3, R4, R5, gws;

	// 见王国栋《板形控制和板形理论》p323

	double k = (1.0 - m_Nu_Wr * m_Nu_Wr) / (PI * m_E_Wr * dxj);
	double Ld = sqrt(0.5 * m_DiaWr * (DeltThk + 16.0 * k * Fj));		// 此处求接触弧长与Hitchikok公式(见孙一康《带钢热连轧的模型与控制》p38)不一致
	double A1 = 0.5 * dxj - dist;
	double A2 = 0.5 * dxj + dist;
	double gh1 = sqrt(A1 * A1 + Ld * Ld);
	double gh2 = sqrt(A2 * A2 + Ld * Ld);
	double gh3 = sqrt(A1 * A1 + 0.25 * m_DiaWr * m_DiaWr);
	double gh4 = sqrt(A2 * A2 + 0.25 * m_DiaWr * m_DiaWr);
	R1 = log((gh2 + A2) / (gh1 - A1));
	R4 = A1 / gh3 + A2 / gh4;
	R5 = log((A1 + gh3) / (gh4 - A2));

	if (A1 == 0)
	{
		R2 = 0;
	}
	else
	{
		R2 = A1 * log((gh1 + Ld) / fabs(A1)) / Ld;
	}

	if (A2 == 0)
	{
		R3 = 0;
	}
	else
	{
		R3 = A2 * log((gh2 + Ld) / fabs(A2)) / Ld;
	}
	gws = k * (R1 + R2 + R3 - 0.5 * R4 / (1.0 - m_Nu_Wr) - R5);
	return gws;
}

//注：系数矩阵应乘力单位kN,计算结果为mm
void CStripModel::A_flat_p()
{
	for (int i = 0; i < 2 * NoPointsY - 1; i++)
	{
		Array_flat_p[i][0] = InfFunCof_flat(cY[NoPointsX - 1][i] * 1e3, cY[NoPointsX - 1][0] * 1e3, (cY[NoPointsX - 1][1] - cY[NoPointsX - 1][0]) / 2 * 1e3, 1e-3*pressureLine[0] * (cY[NoPointsX - 1][1] - cY[NoPointsX - 1][0]) / 2);
		Array_flat_p[i][2 * NoPointsY - 2] = InfFunCof_flat(cY[NoPointsX - 1][i] * 1e3, cY[NoPointsX - 1][2 * NoPointsY - 2] * 1e3, (cY[NoPointsX - 1][2 * NoPointsY - 2] - cY[NoPointsX - 1][2 * NoPointsY - 3]) / 2 * 1e3, 1e-3*pressureLine[2 * NoPointsY - 2] * (cY[NoPointsX - 1][2 * NoPointsY - 2] - cY[NoPointsX - 1][2 * NoPointsY - 3]) / 2);
		for (int j = 1; j < 2 * NoPointsY - 2; j++)
		{
			Array_flat_p[i][j] = InfFunCof_flat(cY[NoPointsX - 1][i] * 1e3, cY[NoPointsX - 1][j] * 1e3, (cY[NoPointsX - 1][j + 1] - cY[NoPointsX - 1][j - 1]) / 2 * 1e3, 1e-3*pressureLine[j] * (cY[NoPointsX - 1][j + 1] - cY[NoPointsX - 1][j - 1]) / 2);
		}

		Array_flat_p_0[0] = InfFunCof_flat(-deviation * 1e3, cY[NoPointsX - 1][0] * 1e3, (cY[NoPointsX - 1][1] - cY[NoPointsX - 1][0]) / 2 * 1e3, 1e-3*pressureLine[0] * (cY[NoPointsX - 1][1] - cY[NoPointsX - 1][0]) / 2);
		Array_flat_p_0[2 * NoPointsY - 2] = InfFunCof_flat(-deviation * 1e3, cY[NoPointsX - 1][2 * NoPointsY - 2] * 1e3, (cY[NoPointsX - 1][2 * NoPointsY - 2] - cY[NoPointsX - 1][2 * NoPointsY - 3]) / 2 * 1e3, 1e-3*pressureLine[2 * NoPointsY - 2] * (cY[NoPointsX - 1][2 * NoPointsY - 2] - cY[NoPointsX - 1][2 * NoPointsY - 3]) / 2);
		for (int j = 1; j < 2 * NoPointsY - 2; j++)
		{
			Array_flat_p_0[j] = InfFunCof_flat(-deviation * 1e3, cY[NoPointsX - 1][j] * 1e3, (cY[NoPointsX - 1][j + 1] - cY[NoPointsX - 1][j - 1]) / 2 * 1e3, 1e-3*pressureLine[j] * (cY[NoPointsX - 1][j + 1] - cY[NoPointsX - 1][j - 1]) / 2);
		}
	}

}

//注：系数矩阵应乘力单位kN,计算结果为mm
void CStripModel::A_flex_B_q_r()
{
	for (int i = 0; i < NB_ALL; i++)
	{
		for (int j = 0; j < NB_ALL; j++)
		{
			Array_flex_q_b_up[i][j] = InfFunCof_flex(x_Roll[i], x_Roll[j], m_Kf_B, m_Ks_B);
			Array_flex_q_b_dn[i][j] = InfFunCof_flex(x_Roll[i], x_Roll[j], m_Kf_B, m_Ks_B);
		}
	}
}

//注：系数矩阵应乘力单位kN,计算结果为mm
void CStripModel::A_flex_W_q_r()
{
	for (int i = 0; i < NB_ALL; i++)
	{
		for (int j = 0; j < NB_ALL; j++)
		{
			Array_flex_q_w_up[i][j] = InfFunCof_flex(x_Roll[i], x_Roll[j], m_Kf_W, m_Ks_W);
			Array_flex_q_w_dn[i][j] = InfFunCof_flex(x_Roll[i], x_Roll[j], m_Kf_W, m_Ks_W);
		}
	}
}

//注：系数矩阵应乘力单位kN,计算结果为mm
void CStripModel::A_flex_q_s()
{
	for (int i = 0; i < 2 * NoPointsY - 1; i++)
	{
		for (int j = 0; j < NB_ALL; j++)
		{
			Array_flex_q_s_up[i][j] = InfFunCof_flex(cY[NoPointsX - 1][i] * 1e3 + deviation * 1e3, x_Roll[j], m_Kf_W, m_Ks_W);
			Array_flex_q_s_dn[i][j] = InfFunCof_flex(cY[NoPointsX - 1][i] * 1e3 + deviation * 1e3, x_Roll[j], m_Kf_W, m_Ks_W);
		}
	}
}

//注：系数矩阵应乘力单位kN,计算结果为mm
void CStripModel::A_flex_p_r()
{
	for (int i = 0; i < NB_ALL; i++)
	{
		for (int j = 0; j < 2 * NoPointsY - 1; j++)
		{
			Array_flex_p_w[i][j] = InfFunCof_flex(x_Roll[i], cY[NoPointsX - 1][j] * 1e3 + deviation * 1e3, m_Kf_W, m_Ks_W);//全带钢轧制力影响
		}
	}
}

//注：系数矩阵应乘力单位kN,计算结果为mm
void CStripModel::A_flex_p_s()
{
	for (int i = 0; i < 2 * NoPointsY - 1; i++)
	{
		for (int j = 0; j < 2 * NoPointsY - 1; j++)
		{
			Array_flex_p_s[i][j] = InfFunCof_flex(cY[NoPointsX - 1][i] * 1e3 + deviation * 1e3, cY[NoPointsX - 1][j] * 1e3 + deviation * 1e3, m_Kf_W, m_Ks_W);
		}
	}
}

double CStripModel::Foppl(double q)
{
	double f,b;
	if (q < 1e-6)
	{
		f = 0;
	}
	else
	{
		b = sqrt(8.0 * q * (m_CB + m_CW) * m_De); //压扁宽度
		f = q * 2.0 * (m_CB * (log(m_DiaBr / b) + CFE) + m_CW * (log(m_DiaWr / b) + CFE));
	}
	return f;
}


void CStripModel::linearFoppl()
{
	for (int i = 0; i < NB_ALL; i++)
	{
		if (StrsR2RUp[i] > dq / 2)
		{
			aFlatUp[i] = (Foppl(StrsR2RUp[i] + dq / 2) - Foppl(StrsR2RUp[i] - dq / 2)) / dq;
			bFlatUp[i] = -aFlatUp[i] * StrsR2RUp[i] + Foppl(StrsR2RUp[i]);
		}
		else
		{
			aFlatUp[i] = Foppl(dq) / dq;
			bFlatUp[i] = 0;
		}

		if (StrsR2RDn[i] > dq / 2)
		{
			aFlatDn[i] = (Foppl(StrsR2RDn[i] + dq / 2) - Foppl(StrsR2RDn[i] - dq / 2)) / dq;
			bFlatDn[i] = -aFlatDn[i] * StrsR2RDn[i] + Foppl(StrsR2RDn[i]);
		}
		else
		{
			aFlatDn[i] = Foppl(dq) / dq;
			bFlatDn[i] = 0;
		}
	}
}

void CStripModel::CalcEffectiveContactLength()
{
	// ========== 计算上辊系有效接触长度 ==========
	effectiveContactLength_Up = 0.0;
	contactSegments_Up = 0;
	bool inContact_Up = false;
	int firstContact_Up = -1;
	int lastContact_Up = -1;
	int contactCount_Up = 0;  // 统计接触节点总数
	
	for (int i = 0; i < NB_ALL; i++)
	{
		// 判断该节点是否接触：接触标志为1 且 辊间力大于阈值
		bool isContact = (flagContactUp[i] == 1 && StrsR2RUp[i] > 1e-6);
		
		if (isContact)
		{
			contactCount_Up++;
			if (firstContact_Up < 0) firstContact_Up = i;
			lastContact_Up = i;
			
			if (!inContact_Up)
			{
				// 进入新的接触段
				contactSegments_Up++;
				inContact_Up = true;
			}
			// 累加接触长度 (使用节点长)
			effectiveContactLength_Up += dx_Roll[i];
		}
		else  // 该节点不接触
		{
			inContact_Up = false;  // 退出接触段
		}
	}
	
	// ========== 计算下辊系有效接触长度 ==========
	effectiveContactLength_Dn = 0.0;
	contactSegments_Dn = 0;
	bool inContact_Dn = false;
	int firstContact_Dn = -1;
	int lastContact_Dn = -1;
	int contactCount_Dn = 0;  // 统计接触节点总数
	
	for (int i = 0; i < NB_ALL; i++)
	{
		// 判断该节点是否接触：接触标志为1 且 辊间力大于阈值
		bool isContact = (flagContactDn[i] == 1 && StrsR2RDn[i] > 1e-6);
		
		if (isContact)
		{
			contactCount_Dn++;
			if (firstContact_Dn < 0) firstContact_Dn = i;
			lastContact_Dn = i;
			
			if (!inContact_Dn)
			{
				// 进入新的接触段
				contactSegments_Dn++;
				inContact_Dn = true;
			}
			// 累加接触长度 (使用节点长)
			effectiveContactLength_Dn += dx_Roll[i];
		}
		else  // 该节点不接触
		{
			inContact_Dn = false;  // 退出接触段
		}
	}
	
	// ========== 计算接触率 ==========
	// 接触率 = 有效接触长度 / 支承辊轴向长度
	contactRatio_Up = (m_LenBr > 0) ? (effectiveContactLength_Up / m_LenBr) : 0.0;
	contactRatio_Dn = (m_LenBr > 0) ? (effectiveContactLength_Dn / m_LenBr) : 0.0;
	
	// ========== 输出诊断信息 ==========
	// 每隔迭代次数为10的倍数或第1次迭代时，输出接触信息
	if (nIterT % 10 == 0 || nIterT == 1)
	{
		cout << "========== 辊间接触信息 (Iteration " << nIterT << ") ==========" << endl;
		cout << "上辊系: 接触节点数 = " << contactCount_Up << "/" << NB_ALL 
		     << " | 接触范围 = [" << firstContact_Up << " -> " << lastContact_Up << "]" << endl;
		cout << "        有效接触长度 = " << effectiveContactLength_Up << " mm" 
		     << " | 接触分段数 = " << contactSegments_Up 
		     << " | 接触率 = " << contactRatio_Up * 100 << "%" << endl;
		
		cout << "下辊系: 接触节点数 = " << contactCount_Dn << "/" << NB_ALL 
		     << " | 接触范围 = [" << firstContact_Dn << " -> " << lastContact_Dn << "]" << endl;
		cout << "        有效接触长度 = " << effectiveContactLength_Dn << " mm" 
		     << " | 接触分段数 = " << contactSegments_Dn 
		     << " | 接触率 = " << contactRatio_Dn * 100 << "%" << endl;
		
		// 如果接触分段数为1但不是所有节点都接触，输出更详细信息
		if ((contactSegments_Up == 1 && contactCount_Up < NB_ALL && contactCount_Up > 0) ||
		    (contactSegments_Dn == 1 && contactCount_Dn < NB_ALL && contactCount_Dn > 0))
		{
			cout << "        [提示] 接触分段为1，说明所有接触节点是连续的" << endl;
			
			// 输出前10个和后10个节点的接触状态（用于诊断）
			cout << "        上辊系前10节点: ";
			for (int i = 0; i < min(10, NB_ALL); i++)
			{
				cout << (flagContactUp[i] == 1 && StrsR2RUp[i] > 1e-6 ? "1" : "0");
			}
			cout << " ... 后10节点: ";
			for (int i = max(0, NB_ALL-10); i < NB_ALL; i++)
			{
				cout << (flagContactUp[i] == 1 && StrsR2RUp[i] > 1e-6 ? "1" : "0");
			}
			cout << endl;
		}
		cout << "=====================================================" << endl;
	}
	
#ifdef MESSAGE_OUT_CALCULATE
	// 详细调试信息输出到文件
	static bool first_call = true;
	ofstream fContact;
	if (first_call)
	{
		fContact.open(".\\1.Result\\ContactInfo.csv", ios::out);
		if (fContact.is_open())
		{
			fContact << "nIterT,ContactSegments_Up,EffectiveLength_Up(mm),ContactRatio_Up,ContactNodes_Up,"
			         << "ContactSegments_Dn,EffectiveLength_Dn(mm),ContactRatio_Dn,ContactNodes_Dn" << endl;
			fContact.close();
		}
		first_call = false;
	}
	
	fContact.open(".\\1.Result\\ContactInfo.csv", ios::app);
	if (fContact.is_open())
	{
		fContact << nIterT << ","
		         << contactSegments_Up << "," << effectiveContactLength_Up << "," << contactRatio_Up << "," << contactCount_Up << ","
		         << contactSegments_Dn << "," << effectiveContactLength_Dn << "," << contactRatio_Dn << "," << contactCount_Dn << endl;
		fContact.close();
	}
	
	// 输出详细的节点接触状态（仅在第一次迭代时）
	if (nIterT == 1)
	{
		fContact.open(".\\1.Result\\ContactDetail.csv", ios::out);
		if (fContact.is_open())
		{
			fContact << "Node_i,x_Roll,flagContactUp,StrsR2RUp,IsContactUp,flagContactDn,StrsR2RDn,IsContactDn" << endl;
			for (int i = 0; i < NB_ALL; i++)
			{
				fContact << i << "," << x_Roll[i] << ","
				         << flagContactUp[i] << "," << StrsR2RUp[i] << "," << (flagContactUp[i] == 1 && StrsR2RUp[i] > 1e-6 ? 1 : 0) << ","
				         << flagContactDn[i] << "," << StrsR2RDn[i] << "," << (flagContactDn[i] == 1 && StrsR2RDn[i] > 1e-6 ? 1 : 0) << endl;
			}
			fContact.close();
		}
	}
#endif
}

void CStripModel::CalrollGap()
{
	for (int i = 0; i < 2 * NoPointsY - 1; i++)
	{
		m_Gap[i] = thickOut[i];
	}

	//轧制力对工作辊的挠曲(轧辊坐标)
	for (int i = 0; i < NB_ALL; i++)
	{
		Yw_p_W[i] = 0;
		for (int j = 0; j < 2 * NoPointsY - 1; j++)
		{
			if (j == 0)
			{
				Yw_p_W[i] += 1e-3 * Array_flex_p_w[i][j] * pressureLine[j] * (cY[NoPointsX - 1][j + 1] - cY[NoPointsX - 1][j]) / 2;
			}
			else if (j == 2 * NoPointsY - 2)
			{
				Yw_p_W[i] += 1e-3 * Array_flex_p_w[i][j] * pressureLine[j] * (cY[NoPointsX - 1][j] - cY[NoPointsX - 1][j - 1]) / 2;
			}
			else
			{
				Yw_p_W[i] += 1e-3 * Array_flex_p_w[i][j] * pressureLine[j] * (cY[NoPointsX - 1][j + 1] - cY[NoPointsX - 1][j - 1]) / 2;
			}
		}
	}

	//轧制力对工作辊的挠曲(轧件坐标)
	for (int i = 0; i < 2 * NoPointsY - 1; i++)
	{
		Yw_p_S[i] = 0;
		for (int j = 0; j < 2 * NoPointsY - 1; j++)
		{
			if (j == 0)
			{
				Yw_p_S[i] += 1e-3 * Array_flex_p_s[i][j] * pressureLine[j] * (cY[NoPointsX - 1][j + 1] - cY[NoPointsX - 1][j]) / 2;
			}
			else if (j == 2 * NoPointsY - 2)
			{
				Yw_p_S[i] += 1e-3 * Array_flex_p_s[i][j] * pressureLine[j] * (cY[NoPointsX - 1][j] - cY[NoPointsX - 1][j - 1]) / 2;
			}
			else
			{
				Yw_p_S[i] += 1e-3 * Array_flex_p_s[i][j] * pressureLine[j] * (cY[NoPointsX - 1][j + 1] - cY[NoPointsX - 1][j - 1]) / 2;
			}
		}
	}


	//轧制力对工作辊的压扁(轧件坐标)
	for (int i = 0; i < 2 * NoPointsY - 1; i++)
	{
		Yw_p_Flat[i] = 0;
		for (int j = 0; j < 2 * NoPointsY - 1; j++)
		{
			if (j == 0)
			{
				Yw_p_Flat[i] += 1e-3 * (Array_flat_p[i][j] /*- Array_flat_p[NoPointsY][j]*/) * pressureLine[j] * (cY[NoPointsX - 1][j + 1] - cY[NoPointsX - 1][j]) / 2;
			}
			else if (j == 2 * NoPointsY - 2)
			{
				Yw_p_Flat[i] += 1e-3 * (Array_flat_p[i][j] /*- Array_flat_p[NoPointsY][j]*/) * pressureLine[j] * (cY[NoPointsX - 1][j] - cY[NoPointsX - 1][j - 1]) / 2;
			}
			else
			{
				Yw_p_Flat[i] += 1e-3 * (Array_flat_p[i][j] /*- Array_flat_p[NoPointsY][j]*/) * pressureLine[j] * (cY[NoPointsX - 1][j + 1] - cY[NoPointsX - 1][j - 1]) / 2;
			}
		}
	}
}
