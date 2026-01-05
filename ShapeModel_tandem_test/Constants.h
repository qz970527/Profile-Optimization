//定义模型中的常量

#ifndef Const_H
#define Const_H
#define NoPointsX 10		//纵向节点数
#define NoPointsY 20		//横向节点数

#define M_MM 1000		//单位转换
#define MM_UM 1000		//单位转换

#define PI 3.1415926535898	

#define CS			1.185					// Factor for shear of cylindrical section 

#define NB_ALL		100			//辊系横向节点数 注：偶数

#define CFE			0.8862					// Elliptical pressure distribution	注：压扁计算用

#define dq			0.2						//计算辊间压扁影响系数时所用q步长

#define FlgAlarm 0
#define FlgOutput 0

#define NoStand 7

#define NoStand_Start 1					//	仿真开始机架号

#define NoStand_End 7					//  仿真结束机架号

#endif 