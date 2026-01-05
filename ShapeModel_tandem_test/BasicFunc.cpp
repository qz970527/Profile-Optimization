#include "stdafx.h"
#include "BasicFunc.h"

// ** Determinant of 2 by 2 matrix
double det2x2 (double a11, double a12,double a21, double a22)
{
	return (a11 * a22 - a12 * a21);
}

//Determinant of 3 by 3 matrix
double det3x3 (double a11, double a12, double a13,
	double a21, double a22, double a23,
	double a31, double a32, double a33)
{
	double det;

	det  = (a11 * det2x2 (a22, a23, a32, a33));
	det -= (a21 * det2x2 (a12, a13, a32, a33));
	det += (a31 * det2x2 (a12, a13, a22, a23));

	return (det);
}

//Regression of form a0 + a1 * x + a2 * x^2
int quad_reg (int count, int order, double *x, double *y, double *a, double res)
{
	double a11;
	double a12 = 0.0;
	double a13 = 0.0;
	double a21;
	double a22;
	double a23 = 0.0;
	double a31;
	double a32;
	double a33 = 0.0;
	double y1 = 0.0;
	double y2 = 0.0;
	double y3 = 0.0;
	double h1;
	double h2;
	double *pdx;
	double *pdy;
	double det;

	a11 = (double)count;

	for (pdx = x, pdy = y; pdx < (x + count); pdx++, pdy++)
	{
		h1 = *pdx;
		h2 = h1 * h1;
		a12 += h1;
		a13 += h2;
		a23 += (h1 * h2);
		a33 += (h2 * h2);
		y1 += *pdy;
		y2 += (*pdy * h1);
		y3 += (*pdy * h2);
	}
	a21 = a12;
	a22 = a13;
	a31 = a13;
	a32 = a23;

	det = det3x3 (a11, a12, a13,
		a21, a22, a23,
		a31, a32, a33);

	if (det != 0.0)
	{
		a[0] = det3x3 ( y1, a12, a13,
			y2, a22, a23,
			y3, a32, a33) / det;
		a[1] = det3x3 (a11,  y1, a13,
			a21,  y2, a23,
			a31,  y3, a33) / det;
		a[2] = det3x3 (a11, a12,  y1,
			a21, a22,  y2,
			a31, a32,  y3) / det;
	}else{
		return (-1);
	}
	return (0);
}

//Normalised regression of form a0 + a2 * x^2 + a4 * x^4
int quartic_reg (int count, double *x, double *y,double *a0, double *a2, double *a4)
{
    /*NOTE: The smallest x value must be 0.0
    **       The largest x value must be the last
    **       in the list.*/
    double a11;
    double a12 = 0.0;
    double a13 = 0.0;
    double a21;
    double a22;
    double a23 = 0.0;
    double a31;
    double a32;
    double a33 = 0.0;
    double y1 = 0.0;
    double y2 = 0.0;
    double y3 = 0.0;
    double x_max;
    double h1;
    double h2;
    double *pdx;
    double *pdy;
    double det;
/*~0*/
    x_max = *(x + count - 1);
/*~0*/
    a11 = (double)count;
/*~3*/
    for (pdx = x, pdy = y; pdx < (x + count); pdx++, pdy++)
/*~1*/{
      h1 = *pdx / x_max;
      h1 *= h1;
      h2 = h1 * h1;
      a12 += h1;
      a13 += h2;
      a23 += (h1 * h2);
      a33 += (h2 * h2);
      y1 += *pdy;
      y2 += (*pdy * h1);
      y3 += (*pdy * h2);
/*~2*/}
    a21 = a12;
    a22 = a13;
    a31 = a13;
    a32 = a23;
/*~0*/
    det = det3x3 (a11, a12, a13,
                  a21, a22, a23,
                  a31, a32, a33);
/*~C*/
    if (det != 0.0)
/*~D*/{
      *a0 = det3x3 ( y1, a12, a13,
                     y2, a22, a23,
                     y3, a32, a33) / det;
      *a2 = det3x3 (a11,  y1, a13,
                    a21,  y2, a23,
                    a31,  y3, a33) / det;
      *a4 = det3x3 (a11, a12,  y1,
                    a21, a22,  y2,
                    a31, a32,  y3) / det;
/*~E*/}else{
      return (-1);
/*~2*/}
    return (0);
/*~2*/}