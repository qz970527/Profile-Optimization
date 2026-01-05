//常用函数
#ifndef BF_H
#define BF_H

#include <cmath>
//等差数列初始化
template<class Vec, class T>
inline void linspace(Vec& vec, T x1, T x2, int count)
{
	if(count>1)
	{
		T deltaX = (x2-x1)/(T)(count-1);
		typename Vec::iterator first = vec.begin();
		for(int i=0; i<count;i++)
		{
			(*first) = x1+(T)i*deltaX; 
			first++;
		}
	}  
}

//线性差值
inline double linearInterp(double x, double x1, double x2, double y1, double y2)
{
	return y1+(y2-y1)*(x-x1)/(x2-x1);
}

inline double interpolate(double x1, double x2, double y1, double y2, double x)
{
	double   y;
	if (fabs(x2 - x1) < 0.000001)
	{
		y = (y1 + y2) / 2.0;
	}
	else
	{
		y = ( (y2-y1) / (x2-x1) ) * (x-x1) + y1;
	}
	return y;
}

//最大最小
#define max(a,b)    (((a) > (b)) ? (a) : (b))
#define min(a,b)    (((a) < (b)) ? (a) : (b))
#define T2(a) ((a)*(a))
#define T3(a) ((a)*(a)*(a))
#define T4(a) ((a)*(a)*(a)*(a))
#define T6(a) ((a)*(a)*(a)*(a)*(a)*(a))
#define T8(a) ((a)*(a)*(a)*(a)*(a)*(a)*(a)*(a))

//上下限
template<class T>
inline void clamp(T &x, T x_min, T x_max)
{
	if ( x < x_min )
	{
		x = x_min;
		return;
	}

	if ( x > x_max )
	{
		x = x_max;
		return;
	}

	return;
}

//#ifdef _DEBUG
//#pragma comment(lib, "CurveFitD.lib")
//#else
//#pragma comment(lib, "CurveFit.lib")
//#endif
////基于正交函数最小二乘拟合
//bool  CurveFit(int m, int n, double *x, double *y, double *_a, double &_Residual);

// ** Determinant of 2 by 2 matrix
double det2x2 (double a11, double a12,double a21, double a22);

//Determinant of 3 by 3 matrix
double det3x3 (double a11, double a12, double a13,
	double a21, double a22, double a23,
	double a31, double a32, double a33);

//Regression of form a0 + a1 * x + a2 * x^2
int quad_reg (int count, int order, double *x, double *y, double *a, double res);
//Normalised regression of form a0 + a2 * x^2 + a4 * x^4
int quartic_reg (int count, double *x, double *y,double *a0, double *a2, double *a4);

inline double sign(double x)	
{
	if( x > 0.0 )
		return 1.0;

	if( x < 0.0 )
		return -1.0;

	if( x = 0.0 )
		return 0.0;

	return 9999.0;
}



#endif 