#include "generateClosedTube.h"



bool isZeroClosed(double x)
{
	if (x > -1e-7 && x < 1e-7)
		return true;
	else return false;
}

bool isEqualClosed(Point3ff p1, Point3ff p2)
{
	if (isZeroClosed(p1.x - p2.x) && isZeroClosed(p1.y - p2.y) && isZeroClosed(p1.z - p2.z))
		return true;
	return false;
}

//double frameAngleClzosed(Point3ff T1, Point3ff N1, Point3ff T2, Point3ff N2)
//{
//	//Rotate frame (T1,N1) in such a way rotated(T1)=T2
//	Point3ff V = Cross(T1, T2);
//	float S = length_P(V, Point3ff(0.0, 0.0, 0.0));
//	float C = Dot(T1, T2);
//
//	//3*3矩阵
//	dlib::matrix<float> Vmat(3, 3);
//	Vmat = 0, -V.z, V.y,
//		V.z, 0, -V.x,
//		-V.y, V.x, 0;
//
//	//rotate matrix
//	dlib::matrix<float> R(3, 3);
//	R = 1, 0, 0,
//		0, 1, 0,
//		0, 0, 1;
//	R = R + Vmat + Vmat * Vmat * (1 - C) / (S * S);
//
//	//rotate first frame
//	dlib::matrix<float> T11(3, 1);
//	T11 = T1.x, T1.y, T1.z;
//	T11 = R * T11;
//	T1.x = T11(0, 0); T1.y = T11(1, 0); T1.z = T11(2, 0);
//
//	dlib::matrix<float> N11(3, 1);
//	N11 = N1.x, N1.y, N1.z;
//	N11 = R * N11;
//	N1.x = N11(0, 0); N1.y = N11(1, 0); N1.z = N11(2, 0);
//
//	//compute rotation along T2 such that rotated(N1)=N2
//	V = Cross(N1, N2);
//	S = Dot(V, T1);
//	C = Dot(N1, N2);
//
//	//return the angle in the range [-pi,pi]
//	double angle = atan2(S, C);
//	return angle;
//}

//用于求最小值theta
Point3ff T1ForOptiClosed, N1ForOptiClosed, T2ForOptiClosed, N2ForOptiClosed, B2ForOptiClosed;

//double functionForOptiClosed(double theta)
//{
//	Point3ff N2 = N2ForOptiClosed * cos(theta) + B2ForOptiClosed * sin(theta);
//	return abs(frameAngleClosed(T1ForOptiClosed, N1ForOptiClosed, T2ForOptiClosed, N2));
//}


//void smoothFramesClosed(vector<Point3ff> T, vector<Point3ff>& N, vector<Point3ff>& B, int nr, int& nstep)
//{
//	int m = N.size();
//	vector<double> theta;		//最终大小为m
//	theta.push_back(0.0);
//	for (int i = 0; i < m - 1; i++)
//	{
//		//rotate frame (T1,N1) by the previous computed angle theta(i)
//		T1ForOptiClosed = T[i];
//		T2ForOptiClosed = T[i + 1];
//		N1ForOptiClosed = N[i] * cos(theta[i]) + B[i] * sin(theta[i]);
//		N2ForOptiClosed = N[i + 1];
//		B2ForOptiClosed = B[i + 1];
//
//		if (isEqualClosed(T1ForOptiClosed, T2ForOptiClosed) && isEqualClosed(N1ForOptiClosed, N2ForOptiClosed))
//		{
//			theta.push_back(0);
//			continue;
//		}
//
//		//compute rotation of frame (T2,N2) in such a way the angle between two consecutive frames is minimized
//
//		double theta_cal = theta[i];
//		//theta_cal=fmin(abs(frameAngle(T1,N1,T2,N[i+1]*cos(theta_cal)+B[i+1]*sin(theta_cal))));
//
//		dlib::find_min_single_variable(functionForOptiClosed, theta_cal);
//
//		theta.push_back(theta_cal);
//	}
//	//检查一下theta有没有特别大的
//	bool isError = false;
//	for (int i = 0; i < theta.size(); i++)
//		if (theta[i] > 1e50)
//		{
//			isError = true;
//			break;
//		}
//	if (isError)
//	{
//		cout << "dlib计算旋转最小帧有bug,旋转角度大于1e50." << endl;
//	}
//
//	//double dangle = 2 * M_PI / nr;	//quantized angle for final frame
//	double dangle = 2 * M_PI;
//	//find angle dangle*nstep more close to theta(end)
//	nstep = round(theta[theta.size() - 1] / dangle);
//	double dth = nstep * dangle - theta[theta.size() - 1];
//
//	//move rotation angles to match final angle = nstep*dangle
//	for (int i = 0; i < theta.size(); i++)
//		theta[i] = theta[i] + i * (dth / (m - 1));
//
//	vector<Point3ff> smoothN, smoothB;
//	for (int i = 0; i < m; i++)
//	{
//		smoothN.push_back(N[i] * cos(theta[i]) + B[i] * sin(theta[i]));
//		smoothB.push_back(N[i] * cos(theta[i] + M_PI / 2) + B[i] * sin(theta[i] + M_PI / 2));
//	}
//	N = smoothN;
//	B = smoothB;
//}


void generateFaceClosed(int type, int nr, int numOfPoints, int nstep, int numOfOutputVertices, vector<face>& returnFace)
{
	//最终nr*(numOfPoints-1)*2个面片 因为首尾顶点相同或极其相近
	for (int i = 0; i < numOfPoints - 1; i++)
	{
		vector<int> ii;
		for (int j = 0; j < nr; j++)
			ii.push_back(i * nr + j);
		ii.push_back(i * nr);
		vector<int> jj;
		if (i == numOfPoints - 2)
		{
			//a mod b=(a%b+b)%b
			int beginIndex = ((nr - nstep) % nr + nr) % nr;
			for (int j = beginIndex; j < nr; j++)
				jj.push_back(j);
			for (int j = 0; j < nr; j++)
				jj.push_back(j);
		}
		else
			for (int j = 0; j < ii.size(); j++)
				jj.push_back(ii[j] + nr);
		for (int k = 0; k < nr; k++)
		{
			int ia = ii[k], ic = ii[k + 1], ib = jj[k], id = jj[k + 1];
			int currentType = type;
			if (type == 3)
			{
				if ((i + k) % 2 == 0)
					currentType = 1;
				else
					currentType = 2;
			}
			else if (type == 4)
			{
				if ((i + k) % 2 == 0)
					currentType = 2;
				else
					currentType = 1;
			}

			/*if (currentType == 0)
			{
				//暂不用四边形网格
				//face (ia,ic,id,ib)
			}*/
			if (currentType == 1)
			{
				//        b---d 
				// mode 1 | / |    
				//        a---c           
				returnFace.push_back(face(ia + numOfOutputVertices, id + numOfOutputVertices, ic + numOfOutputVertices));
				returnFace.push_back(face(ia + numOfOutputVertices, ib + numOfOutputVertices, id + numOfOutputVertices));
			}
			else if (currentType == 2)
			{
				//		  b---d 
				// mode 2 | \ |  
				//		  a---c
				returnFace.push_back(face(ib + numOfOutputVertices, ic + numOfOutputVertices, ia + numOfOutputVertices));
				returnFace.push_back(face(ib + numOfOutputVertices, id + numOfOutputVertices, ic + numOfOutputVertices));
			}
			else
			{
				cout << "Unexpected type: " << currentType << "!" << endl;
			}

		}
	}
}




void generateClosedTube(Point3ff direction, vector<vector<Point3ff> > inputVertices, double R, int nr, int type, double alpha, double beta, vector<Point3ff>& outputVertices, vector<face>& outputFace)
{
	//输入检查 略过


	int numOfContours = inputVertices.size();
	for (int contourIndex = 0; contourIndex < numOfContours; contourIndex++)
	{
		//取出当前轮廓顶点序列
		vector<Point3ff> currentContour = inputVertices[contourIndex];
		//currentContour.pop_back();
		int numOfPoints = currentContour.size();


		//20220122 自己计算每个顶点的T,N,B
		//T 切向量 顶点所在两个线段切向之和
		//N 正法向 首尾端点任选一个垂直T的即可 其余顶点为两个线段所成夹角一半
		//B 副法向 B=T×N

		vector<Point3ff> T, N, B;
		//计算T
		vector<Point3ff> dp;	//两个顶点的差值
		for (int i = 0; i < currentContour.size() - 1; i++)
			dp.push_back(currentContour[i + 1] - currentContour[i]);
		for (int i = 0; i < dp.size(); i++)
		{
			float len = length_P(dp[i], Point3ff(0.0, 0.0, 0.0));
			dp[i] = dp[i] / len;
		}
		T.push_back(dp[0]);
		for (int i = 0; i < dp.size() - 1; i++)
		{
			T.push_back(dp[i] + dp[i + 1]);
		}
		T.push_back(dp[dp.size() - 1]);

		//标准化T
		for (int i = 0; i < T.size(); i++)
		{
			float len = length_P(T[i], Point3ff(0.0, 0.0, 0.0));
			T[i] = T[i] / len;
		}

		//计算N
		//首尾 从T的垂直平面上任选一个作为N
		//任选一个不平行于T的向量M,N=T×M
		/*
		Point3ff beginM(1, 0, 0);
		if (isZeroClosed(T[0].y) && isZeroClosed(T[0].z))
			beginM = Point3ff(0, 1, 0);
		N.push_back(Cross(T[0], beginM));

		//中间 
		for (int i = 1; i < currentContour.size() - 1; i++)
		{
			Point3ff p1 = currentContour[i - 1] - currentContour[i];
			Point3ff p2 = currentContour[i + 1] - currentContour[i];
			p1 = p1 / length_P(p1, Point3ff(0.0, 0.0, 0.0));
			p2 = p2 / length_P(p2, Point3ff(0.0, 0.0, 0.0));
			Point3ff p = p1 + p2;
			//如果是直线,p1+p2为零向量
			if (isEqualClosed(p, Point3ff(0, 0, 0)))
			{
				//使用p2作为切向,生成N
				Point3ff M(1, 0, 0);
				if (isZeroClosed(p2.y) && isZeroClosed(p2.z))
					M = Point3ff(0, 1, 0);
				p = Cross(p2, M);
			}
			N.push_back(p);
		}

		Point3ff endM(1, 0, 0);
		int endIndexOfT = T.size() - 1;
		if (isZeroClosed(T[endIndexOfT].y) && isZeroClosed(T[endIndexOfT].z))
			endM = Point3ff(0, 1, 0);
		N.push_back(Cross(T[endIndexOfT], endM));

		//标准化N
		for (int i = 0; i < N.size(); i++)
		{
			float len = length_P(N[i], Point3ff(0.0, 0.0, 0.0));
			N[i] = N[i] / len;
		}

		//计算B
		for (int i = 0; i < N.size(); i++)
			B.push_back(Cross(T[i], N[i]));
		*/


		//闭环
		Point3ff TT = T[0] + T[T.size() - 1];
		TT = TT / length_P(TT, Point3ff(0.0, 0.0, 0.0));
		//Point3ff NN = N[0] + N[N.size() - 1];
		//NN = NN / length_P(NN, Point3ff(0.0, 0.0, 0.0));
		//Point3ff BB = Cross(TT, NN);

		T[0] = TT, T[T.size() - 1] = TT;
		//N[0] = NN, N[N.size() - 1] = NN;
		//B[0] = BB, B[B.size() - 1] = BB;

		//Smooth
		int nstep = 0;
		//smoothFramesClosed(T, N, B, nr, nstep);
		//二维将N设为(0,0,1),B叉积

		N.resize(T.size());
		B.resize(T.size());
		for (int i = 0; i < N.size(); i++)
		{
			N[i] = direction;
			B[i] = Cross(T[i], N[i]);
		}

		//List of points
		//outputVertices.clear();
		int numOfOutputVertices = outputVertices.size();	//加入之前已经有这么多顶点了
		/*if (type == 0)
			outputVertices.resize(numOfPoints * nr);
		else
			outputVertices.resize(numOfPoints * nr+2);
		*/
		vector<float> ss, rr;
		for (int i = 0; i < nr + 1; i++)
		{
			float tt = 2 * M_PI * i / nr;
			ss.push_back(R * cos(tt + M_PI / 4) * alpha);
			rr.push_back(R * sin(tt + M_PI / 4) * beta);
		}
		for (int i = 0; i < numOfPoints-1; i++)
		{
			Point3ff thePoint = currentContour[i];
			for (int k = 0; k < nr; k++)
			{
				Point3ff p = B[i] * ss[k] + N[i] * rr[k];
				p = thePoint + p;
				outputVertices.push_back(p);
			}
		}


		//计算面片的顶点连接情况
		generateFaceClosed(type, nr, numOfPoints, nstep, numOfOutputVertices, outputFace);

	}

}