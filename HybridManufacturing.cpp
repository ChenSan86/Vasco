#include "HybridManufacturing.h"
#include <stdlib.h>
#include <igl/readOBJ.h>
#include <igl/writeOBJ.h>
#include <array>
#include <vector>
#include <omp.h>

bool check_inside_2(Point_2 pt, Point_2* pgn_begin, Point_2* pgn_end, K traits)
{
	switch (CGAL::bounded_side_2(pgn_begin, pgn_end, pt, traits))
	{
	case CGAL::ON_BOUNDED_SIDE:
		return true;
		break;
	case CGAL::ON_BOUNDARY:
		return true;
		break;
	case CGAL::ON_UNBOUNDED_SIDE:
		return false;
		break;
	}
}
vector<Eigen::Matrix3d> HybridManufacturing::_load_matrices(const std::string& filename)
{
    ifstream in(filename);
    vector<Eigen::Matrix3d> matrices;
    double v[9];
    while (in)
    {
        for (int i = 0; i < 9; ++i)
            in >> v[i];
        if (in)
        {
            Eigen::Matrix3d m;
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                    m(r, c) = v[r * 3 + c];
            matrices.push_back(m);
        }
    }
    return matrices;
}
vector<OriModel> HybridManufacturing::_load_ori_model(const vector<Eigen::Matrix3d> all_rotMatrix, Eigen::MatrixXd V1, Eigen::MatrixXi F1, Eigen::MatrixXd N1){
	vector<OriModel> result;
	int max_iterations = all_rotMatrix.size();
	OriModel m_origin = {V1,F1,N1,0.0};
	result.resize(max_iterations + 1);
	result[max_iterations] = m_origin;
	for (int i = 0; i < max_iterations;i++){
		Eigen::MatrixXd V;
        Eigen::MatrixXi F;
        Eigen::MatrixXd N;
		Eigen::Matrix3d rotation_matrix = all_rotMatrix[i];
        V = V1 * rotation_matrix.transpose();
        N = N1 * rotation_matrix.transpose();
        F = F1;
		OriModel m = {V,F,N,0.0};
		result[i] = m;
	}
	return result;
}


HybridManufacturing::HybridManufacturing(std::string file_name, std::string suf, Eigen::MatrixXd V, Eigen::MatrixXi F, Eigen::MatrixXd NN,const std::string& filename)
{
	this->V = V;
	this->F = F;
	this->NN = NN;
	this->file_name = file_name;
	this->suf = suf;
	cout<<1<<endl;
	vector<Eigen::Matrix3d> rotation_matrices = _load_matrices(filename);
	cout<<2<<endl;
	this->all_model = _load_ori_model(rotation_matrices,V,F,NN);
}


HybridManufacturing::HybridManufacturing(std::string file_name, std::string suf, Eigen::MatrixXd V, Eigen::MatrixXi F, Eigen::MatrixXd NN)
{
	this->V = V;
	this->F = F;
	this->NN = NN;
	this->file_name = file_name;
	this->suf = suf;
}



HybridManufacturing::~HybridManufacturing()
{
}
void HybridManufacturing::clean_cache(){
	all_voronoi_cells.clear();
	V_bottom.clear();
	
	flag_voronoi_has_been_printed.clear();
	num_inaccessible_points = 0;
}
void HybridManufacturing::GetVoronoiCells()
{
	int start_time = clock();
	double threshold_z = -1;
	vector<vector<Eigen::Vector3d>> all_lines;
	double min_z = MAX_D;

	for (int i = 0; i < V.rows(); i++)
		min_z = min(min_z, V(i, 2));
	for (int i = 0; i < V.rows(); i++)
	{
		if (V(i, 2) - min_z > threshold_z)
		{
			VoronoiCell new_cell;
			vector<Eigen::MatrixXd> all_boundary_V;
			vector<int> index_of_adjacent_F;
			index_of_adjacent_F.clear();
			vector<int> index_of_adjacent_V;
			index_of_adjacent_V.clear();

			//======================================独立===========================================

			// 每个顶点都可以单独地遍历所有的面，这个过程是可以并行的
			// 可以用 cuda 加速

			for (int j = 0; j < F.rows(); j++)
			{
				for (int k = 0; k < 3; k++)
				{
					if (F(j, k) == i)
					{
						index_of_adjacent_F.push_back(j);
					}
				}
			}
			//============================

			int index_begin, index_end;
			int index_first_begin;
			for (int j = 0; j < 3; j++)
				if (F(index_of_adjacent_F[0], j) == i)
				{
					index_begin = F(index_of_adjacent_F[0], (j + 1) % 3);
					index_end = F(index_of_adjacent_F[0], (j + 2) % 3);
					index_first_begin = index_begin;
					break;
				}
			index_of_adjacent_V.push_back(index_begin);
			int cont_num = 1;
			while (index_end != index_first_begin)
			{
				for (int j = cont_num; j < index_of_adjacent_F.size(); j++)
				{
					for (int k = 0; k < 3; k++)
					{
						if (F(index_of_adjacent_F[j], k) == i)
						{
							if (F(index_of_adjacent_F[j], (k + 1) % 3) == index_end)
							{
								index_begin = F(index_of_adjacent_F[j], (k + 1) % 3);
								index_end = F(index_of_adjacent_F[j], (k + 2) % 3);
								index_of_adjacent_V.push_back(index_begin);
								swap(index_of_adjacent_F[j], index_of_adjacent_F[cont_num]);
								cont_num++;
							}
							else if (F(index_of_adjacent_F[j], (k + 2) % 3) == index_end)
							{
								index_begin = F(index_of_adjacent_F[j], (k + 2) % 3);
								index_end = F(index_of_adjacent_F[j], (k + 1) % 3);
								index_of_adjacent_V.push_back(index_begin);
								swap(index_of_adjacent_F[j], index_of_adjacent_F[cont_num]);
								cont_num++;
							}
						}
					}
				}
			}
			for (int j = 0; j < index_of_adjacent_F.size(); j++)
			{
				double na = (V(F(index_of_adjacent_F[j], 1), 1) - V(F(index_of_adjacent_F[j], 0), 1)) * (V(F(index_of_adjacent_F[j], 2), 2) - V(F(index_of_adjacent_F[j], 0), 2)) - (V(F(index_of_adjacent_F[j], 1), 2) - V(F(index_of_adjacent_F[j], 0), 2)) * (V(F(index_of_adjacent_F[j], 2), 1) - V(F(index_of_adjacent_F[j], 0), 1));
				double nb = (V(F(index_of_adjacent_F[j], 1), 2) - V(F(index_of_adjacent_F[j], 0), 2)) * (V(F(index_of_adjacent_F[j], 2), 0) - V(F(index_of_adjacent_F[j], 0), 0)) - (V(F(index_of_adjacent_F[j], 1), 0) - V(F(index_of_adjacent_F[j], 0), 0)) * (V(F(index_of_adjacent_F[j], 2), 2) - V(F(index_of_adjacent_F[j], 0), 2));
				double nc = (V(F(index_of_adjacent_F[j], 1), 0) - V(F(index_of_adjacent_F[j], 0), 0)) * (V(F(index_of_adjacent_F[j], 2), 1) - V(F(index_of_adjacent_F[j], 0), 1)) - (V(F(index_of_adjacent_F[j], 1), 1) - V(F(index_of_adjacent_F[j], 0), 1)) * (V(F(index_of_adjacent_F[j], 2), 0) - V(F(index_of_adjacent_F[j], 0), 0));
				Eigen::Vector3d vn(na, nb, nc);
				// new_cell.site_normal.m_x += vn[0];
				// new_cell.site_normal.m_y += vn[1];
				// new_cell.site_normal.m_z += vn[2];
				Eigen::Matrix3d rotMatrix;

				Eigen::Vector3d vectorBefore(0, 0, 1);
				rotMatrix = Eigen::Quaterniond::FromTwoVectors(vectorBefore, vn).toRotationMatrix();
				vector<Eigen::MatrixXd> current_V;
				Eigen::MatrixXd temp_V;
				temp_V.resize(3, 1);
				temp_V(0, 0) = V(i, 0);
				temp_V(1, 0) = V(i, 1);
				temp_V(2, 0) = V(i, 2);
				current_V.push_back(temp_V);
				// faith
				if (index_of_adjacent_V.size() > j)
				{
					temp_V(0, 0) = V(index_of_adjacent_V[j], 0);
				}
				else
				{
					throw std::out_of_range("Index out of range");
				}
				temp_V(0, 0) = V(index_of_adjacent_V[j], 0);
				temp_V(1, 0) = V(index_of_adjacent_V[j], 1);
				temp_V(2, 0) = V(index_of_adjacent_V[j], 2);
				current_V.push_back(temp_V);
				temp_V(0, 0) = V(index_of_adjacent_V[(j + 1) % index_of_adjacent_V.size()], 0);
				temp_V(1, 0) = V(index_of_adjacent_V[(j + 1) % index_of_adjacent_V.size()], 1);
				temp_V(2, 0) = V(index_of_adjacent_V[(j + 1) % index_of_adjacent_V.size()], 2);
				current_V.push_back(temp_V);
				for (int k = 0; k < current_V.size(); k++)
				{
					current_V[k] = rotMatrix.inverse() * current_V[k];
				}

				/*double x1 = current_V[0](0, 0), x2 = current_V[1](0, 0);
				double y1 = current_V[0](1, 0), y2 = current_V[1](1, 0);
				double B1 = 1, A1 = (x1 - x2) / (y1 - y2); double C1 = -((y1 + y2) / 2 + A1 * (x1 + x2) / 2);
				x1 = current_V[0](0, 0), x2 = current_V[2](0, 0);
				y1 = current_V[0](1, 0), y2 = current_V[2](1, 0);
				double B2 = 1, A2 = (x1 - x2) / (y1 - y2); double C2 = -((y1 + y2) / 2 + A2 * (x1 + x2) / 2);

				Eigen::MatrixXd new_V;
				new_V.resize(3, 1);
				new_V(0, 0) = (C2 * B1 - C1 * B2) / (A1 * B2 - A2 * B1);
				new_V(1, 0) = (C1 * A2 - C2 * A1) / (A1 * B2 - A2 * B1);
				new_V(2, 0) = current_V[0](2, 0);*/

				Eigen::MatrixXd new_V;
				new_V.resize(3, 1);
				new_V(0, 0) = (current_V[0](0, 0) + current_V[1](0, 0) + current_V[2](0, 0)) / 3;
				new_V(1, 0) = (current_V[0](1, 0) + current_V[1](1, 0) + current_V[2](1, 0)) / 3;
				new_V(2, 0) = current_V[0](2, 0);

				rotMatrix = Eigen::Quaterniond::FromTwoVectors(vn, vectorBefore).toRotationMatrix();
				new_V = rotMatrix.inverse() * new_V;
				all_boundary_V.push_back(new_V);

				if (all_boundary_V.size() == 2)
				{
					Eigen::Vector3d v1 = Eigen::Vector3d(V(i, 0), V(i, 1), V(i, 2));
					Eigen::Vector3d v2 = Eigen::Vector3d(all_boundary_V[0](0, 0), all_boundary_V[0](1, 0), all_boundary_V[0](2, 0));
					Eigen::Vector3d v3 = Eigen::Vector3d(all_boundary_V[1](0, 0), all_boundary_V[1](1, 0), all_boundary_V[1](2, 0));
					// double ans = (v2.x() - v1.x()) * (v2.y() - v3.y()) - (v2.y() - v1.y()) * (v2.x() - v3.x());
					// if (ans > 0)	//is clockwise
					//	swap(v2, v3);
					double na = (v2.y() - v1.y()) * (v3.z() - v1.z()) - (v2.z() - v1.z()) * (v3.y() - v1.y());
					double nb = (v2.z() - v1.z()) * (v3.x() - v1.x()) - (v2.x() - v1.x()) * (v3.z() - v1.z());
					double nc = (v2.x() - v1.x()) * (v3.y() - v1.y()) - (v2.y() - v1.y()) * (v3.x() - v1.x());
					Eigen::Vector3d vn_2(na, nb, nc);
					if (vn.dot(vn_2) < 0)
						swap(all_boundary_V[0], all_boundary_V[1]);
				}
			}

			// new_cell.site_normal /= index_of_adjacent_F.size();
			// new_cell.site_normal.Normalized();
			// new_cell.index_of_V = i;
			new_cell.is_available = true;
			new_cell.site = i;
			new_cell.adjacent_cells = index_of_adjacent_V;
			vector<Eigen::Vector3d> temp_lines;
			all_lines.push_back(temp_lines);
			for (int j = 0; j < all_boundary_V.size(); j++)
			{
				Eigen::Vector3d temp_vec(all_boundary_V[j](0, 0), all_boundary_V[j](1, 0), all_boundary_V[j](2, 0));
				all_lines[all_lines.size() - 1].push_back(temp_vec);
				new_cell.all_points_in_polygon.push_back(Vector3(all_boundary_V[j](0, 0), all_boundary_V[j](1, 0), all_boundary_V[j](2, 0)));
			}
			all_voronoi_cells.push_back(new_cell);
		}
		else
		{
			V_bottom.push_back(Vector3(V(i, 0), V(i, 1), V(i, 2)));
			VoronoiCell new_cell;
			new_cell.is_available = false;
			all_voronoi_cells.push_back(new_cell);
		}
	}
	int end_time = clock();

	Visual vis;
	if (open_vis_voronoi == true)
		vis.generateModelForRendering_8(all_lines, file_name + "_voronoi.obj");
	
}


int HybridManufacturing::CollisionDetectionForSubtractiveManufacturing(cutter the_nozzle, clock_t start_time_collision)
{
	ofstream cutter_file(file_name + "_cutter.txt");

	if (if_keep_other_info)
		cutter_file << the_nozzle.cylinder_r << " " << the_nozzle.cylinder_height << " " << the_nozzle.carriage_r << " " << the_nozzle.carriage_height << endl;
	clock_t start_time, end_time;
	clock_t start_time_2, end_time_2;
	clock_t start_time_3, end_time_3;
	clock_t start_time_4, end_time_4;
	double sum_time = 0;
	int test_cont_num = 0;

	start_time = clock();

	string file_name_2 = file_name;
	int cont_num = 0;
	sampling_subtractive.OrientationSamplePoints();
	Eigen::Matrix3d rotMatrix;
	std::vector<bool> flag_accessible_points;
	std::vector<bool> flag_covering_points;

	ofstream file_out(file_name + "_ori_" + suf+ "_collision_detection.txt");

	vector<bool> is_accessible_points(V.rows());
	for (int i = 0; i < V.rows(); i++)
		is_accessible_points[i] = true;

	flag_accessible_points.resize(all_voronoi_cells.size());
	flag_covering_points.resize(all_voronoi_cells.size());
	flag_voronoi_has_been_printed.resize(all_voronoi_cells.size());

	for (int i = 0; i < all_voronoi_cells.size(); i++)
	{
		flag_accessible_points[i] = false;
		flag_voronoi_has_been_printed[i] = true;
		flag_covering_points[i] = false;
	}

	for (int ori = 0; ori < sampling_subtractive.sample_points.size(); ori++)
	{

		///////////////////rotate/////////////////////
		std::vector<Eigen::MatrixXd> temp_V;
		temp_V.resize(V.rows());
		for (int i = 0; i < V.rows(); i++)
		{
			temp_V[i].resize(3, 1);
			temp_V[i](0, 0) = V.row(i).x();
			temp_V[i](1, 0) = V.row(i).y();
			temp_V[i](2, 0) = V.row(i).z();
		}
		vector<std::vector<Eigen::MatrixXd>> temp_new_V;
		temp_new_V.resize(V.rows());
		for (int i = 0; i < V.rows(); i++)
		{
			temp_new_V[i].resize(all_voronoi_cells[i].all_points_in_polygon.size());
			for (int k = 0; k < temp_new_V[i].size(); k++)
			{
				temp_new_V[i][k].resize(3, 1);
				temp_new_V[i][k](0, 0) = all_voronoi_cells[i].all_points_in_polygon[k].m_x;
				temp_new_V[i][k](1, 0) = all_voronoi_cells[i].all_points_in_polygon[k].m_y;
				temp_new_V[i][k](2, 0) = all_voronoi_cells[i].all_points_in_polygon[k].m_z;
			}
		}

		Eigen::Vector3d vectorBefore(0, 0, 1);
		Eigen::Vector3d vectorAfter(sampling_subtractive.sample_points[ori].x, sampling_subtractive.sample_points[ori].y, sampling_subtractive.sample_points[ori].z);
		rotMatrix = Eigen::Quaterniond::FromTwoVectors(vectorBefore, vectorAfter).toRotationMatrix();
		for (int i = 0; i < V.rows(); i++)
			temp_V[i] = rotMatrix.inverse() * temp_V[i];
		for (int i = 0; i < V.rows(); i++)
			for (int j = 0; j < temp_new_V[i].size(); j++)
				temp_new_V[i][j] = rotMatrix.inverse() * temp_new_V[i][j];
		//////////////////////////////////////////////

		/////////////////calculate normal//////////////////
		// vector<vector<Vector3>> all_normal_of_triangles_in_cells;
		vector<Vector3> all_normal_of_cells;
		// all_normal_of_triangles_in_cells.resize(all_voronoi_cells.size());
		all_normal_of_cells.resize(all_voronoi_cells.size());

		vector<vector<cv::Point3d>> temp_vis;
		for (int i = 0; i < all_voronoi_cells.size(); i++)
		{
			if (all_voronoi_cells[i].is_available == true)
			{
				// all_normal_of_triangles_in_cells[i].resize(all_voronoi_cells[i].all_points_in_polygon.size());
				all_normal_of_cells[i].m_x = all_normal_of_cells[i].m_y = all_normal_of_cells[i].m_z = 0;
				for (int j = 0; j < 1; j++)
				{
					Vector3 v1 = Vector3(temp_V[all_voronoi_cells[i].site](0, 0), temp_V[all_voronoi_cells[i].site](1, 0), temp_V[all_voronoi_cells[i].site](2, 0));
					Vector3 v2 = Vector3(temp_new_V[i][j](0, 0), temp_new_V[i][j](1, 0), temp_new_V[i][j](2, 0));
					Vector3 v3 = Vector3(temp_new_V[i][(j + 1) % all_voronoi_cells[i].all_points_in_polygon.size()](0, 0), temp_new_V[i][(j + 1) % all_voronoi_cells[i].all_points_in_polygon.size()](1, 0), temp_new_V[i][(j + 1) % all_voronoi_cells[i].all_points_in_polygon.size()](2, 0));
					double ans = (v2.m_x - v1.m_x) * (v2.m_y - v3.m_y) - (v2.m_y - v1.m_y) * (v2.m_x - v3.m_x);
					// if (ans > 0)	//is clockwise
					//	swap(v2, v3);
					double na = (v2.m_y - v1.m_y) * (v3.m_z - v1.m_z) - (v2.m_z - v1.m_z) * (v3.m_y - v1.m_y);
					double nb = (v2.m_z - v1.m_z) * (v3.m_x - v1.m_x) - (v2.m_x - v1.m_x) * (v3.m_z - v1.m_z);
					double nc = (v2.m_x - v1.m_x) * (v3.m_y - v1.m_y) - (v2.m_y - v1.m_y) * (v3.m_x - v1.m_x);
					Vector3 vn(na, nb, nc);
					// all_normal_of_triangles_in_cells[i][j] = vn;
					all_normal_of_cells[i].m_x += vn.m_x;
					all_normal_of_cells[i].m_y += vn.m_y;
					all_normal_of_cells[i].m_z += vn.m_z;
				}
				all_normal_of_cells[i] /= all_voronoi_cells[i].all_points_in_polygon.size();
				all_normal_of_cells[i].Normalized();

				all_voronoi_cells[i].all_normal_in_all_ori.push_back(all_normal_of_cells[i]);

				vector<cv::Point3d> temp_vec;
				temp_vis.push_back(temp_vec);
				cv::Point3d v_site = cv::Point3d(temp_V[all_voronoi_cells[i].site](0, 0), temp_V[all_voronoi_cells[i].site](1, 0), temp_V[all_voronoi_cells[i].site](2, 0));
				cv::Point3d v_normal = cv::Point3d(all_normal_of_cells[i].m_x * 3 + v_site.x, all_normal_of_cells[i].m_y * 3 + v_site.y, all_normal_of_cells[i].m_z * 3 + v_site.z);
				temp_vis[temp_vis.size() - 1].push_back(v_site);
				temp_vis[temp_vis.size() - 1].push_back(v_normal);
			}
		}
		if (ori == 0)
		{
			Visual vis_normal;
			// vis_normal.generateModelForRendering_9(temp_vis, file_name);
		}
		//////////////////////////////////////////////////

		///////////////////collision detection////////////////////////
		int cont_accessible_points = 0, cont_unaccessible_points = 0;
		double circle_r;

		vector<double> max_z_of_cells(all_voronoi_cells.size());

		for (int i = 0; i < all_voronoi_cells.size(); i++)
		{
			max_z_of_cells[i] = MIN_D;
			for (int j = 0; j < all_voronoi_cells[i].all_points_in_polygon.size(); j++)
				max_z_of_cells[i] = max(max_z_of_cells[i], temp_new_V[i][j](2, 0));
		}

		for (int i = 0; i < all_voronoi_cells.size(); i++)
		{
			if (flag_accessible_points[i] == true)
			{
				cont_accessible_points++;
				continue;
			}
			cont_unaccessible_points++;
			bool jud_collision = false;
			Vector3 center_point;
			if (all_voronoi_cells[i].is_available == true)
			{
				center_point.m_x = temp_V[all_voronoi_cells[i].site](0, 0) + the_nozzle.cylinder_r * all_normal_of_cells[i].m_x;
				center_point.m_y = temp_V[all_voronoi_cells[i].site](1, 0) + the_nozzle.cylinder_r * all_normal_of_cells[i].m_y;
				center_point.m_z = temp_V[all_voronoi_cells[i].site](2, 0) + the_nozzle.cylinder_r * all_normal_of_cells[i].m_z;
			}

			for (int ii = 0; ii < all_voronoi_cells.size(); ii++)
			{
				if (i != ii && all_voronoi_cells[i].is_available == true && all_voronoi_cells[ii].is_available == true)
				{

					// 碰撞检测，三角形与竖直圆柱，暂时用顶点判断//
					bool jud_collision_2 = false;
					// Vector3 v1 = Vector3 (temp_V[all_voronoi_cells[ii].site](0,0), temp_V[all_voronoi_cells[ii].site](1, 0), temp_V[all_voronoi_cells[ii].site](2, 0));
					Vector3 v_boundary;
					if (max_z_of_cells[ii] - center_point.m_z <= 0)
					{
						jud_collision = false;
						continue;
					}
					else if (max_z_of_cells[ii] - center_point.m_z > the_nozzle.cylinder_height + the_nozzle.ball_r + the_nozzle.carriage_height)
					{
						jud_collision = true;
						break;
					}
					else if (max_z_of_cells[ii] - center_point.m_z > the_nozzle.cylinder_height + the_nozzle.ball_r)
					{
						if (sqrt(pow(temp_new_V[ii][0](0, 0) - center_point.m_x, 2) + pow(temp_new_V[ii][0](1, 0) - center_point.m_y, 2)) > the_nozzle.carriage_r + 5)
						{
							jud_collision = false;
							continue;
						}
					}
					else if (max_z_of_cells[ii] - center_point.m_z <= the_nozzle.cylinder_height + the_nozzle.ball_r)
					{
						if (sqrt(pow(temp_new_V[ii][0](0, 0) - center_point.m_x, 2) + pow(temp_new_V[ii][0](1, 0) - center_point.m_y, 2)) > the_nozzle.cylinder_r + 5)
						{
							jud_collision = false;
							continue;
						}
					}
					for (int j = 0; j < all_voronoi_cells[ii].all_points_in_polygon.size(); j++)
					{
						v_boundary = Vector3(temp_new_V[ii][j](0, 0), temp_new_V[ii][j](1, 0), temp_new_V[ii][j](2, 0));
						double diff_z = v_boundary.m_z - center_point.m_z;
						if (diff_z <= 0)
						{
							continue;
						}
						else if (diff_z <= the_nozzle.cylinder_r + the_nozzle.cylinder_height)
						{
							if (pow(v_boundary.m_x - center_point.m_x, 2) + pow(v_boundary.m_y - center_point.m_y, 2) - pow(the_nozzle.cylinder_r, 2) < 0)
							{
								jud_collision_2 = true;
								break;
							}
						}
						else if (diff_z <= the_nozzle.cylinder_r + the_nozzle.cylinder_height + the_nozzle.carriage_height)
						{
							if (pow(v_boundary.m_x - center_point.m_x, 2) + pow(v_boundary.m_y - center_point.m_y, 2) - pow(the_nozzle.carriage_r, 2) < 0)
							{
								jud_collision_2 = true;
								break;
							}
						}
						// v3 = Vector3(temp_new_V[ii][(j + 1) % all_voronoi_cells[ii].all_points_in_polygon.size()](0, 0), temp_new_V[ii][(j + 1) % all_voronoi_cells[ii].all_points_in_polygon.size()](1, 0), temp_new_V[ii][(j + 1) % all_voronoi_cells[ii].all_points_in_polygon.size()](2, 0));
						// jud_collision_2 = JudgeIntersectTriangleAndCircle(v1, v2 , v3, center_point, the_nozzle.cylinder_r);
					}
					if (jud_collision_2 == true)
					{
						jud_collision = true;
						break;
					}
					//////////////////
				}
			}
			if (jud_collision == false)
			{
				flag_accessible_points[i] = true;
			}
		}
		num_inaccessible_points = cont_unaccessible_points;
		if (if_debug == true)
		{
			std::cout << "id of orientation:" << ori << endl;
			std::cout << "number of accessible points:" << cont_accessible_points << endl;
			std::cout << "number of unaccessible points:" << cont_unaccessible_points << endl
				<< endl;
		}
		// break;
	}
	end_time = clock();
	clock_t end_time_collision = clock();
	clock_t start_time_obscure = clock();
	int cont_number_2 = 0;
	std::vector<Eigen::MatrixXd> vis_red_points;
	std::vector<Eigen::MatrixXd> vis_green_points;
	std::vector<Eigen::MatrixXd> temp_V_vis;
	std::vector<Eigen::MatrixXd> vis_most_green_points;
	std::vector<int> new_flag_covering_points(V.rows(), 0);
	vector<double> color_map;
	temp_V_vis.resize(V.rows());
	if (open_calculate_collision_points == true)
	{
		sampling_subtractive.OrientationSamplePoints_2();
		vector<int> cont_covered_points(V.rows());

		for (int i = 0; i < V.rows(); i++)
			cont_covered_points[i] = 0;
		int cont_all_covered_points = 0;
		for (int ori = 0; ori < sampling_subtractive.sample_points.size(); ori++)
		{
			/*cout << ori << endl;*/
			std::vector<Eigen::MatrixXd> temp_V;
			temp_V.resize(V.rows());
			for (int i = 0; i < V.rows(); i++)
			{
				temp_V[i].resize(3, 1);
				temp_V[i](0, 0) = V.row(i).x();
				temp_V[i](1, 0) = V.row(i).y();
				temp_V[i](2, 0) = V.row(i).z();
			}
			vector<std::vector<Eigen::MatrixXd>> temp_new_V;
			temp_new_V.resize(V.rows());
			for (int i = 0; i < V.rows(); i++)
			{
				temp_new_V[i].resize(all_voronoi_cells[i].all_points_in_polygon.size());
				for (int k = 0; k < temp_new_V[i].size(); k++)
				{
					temp_new_V[i][k].resize(3, 1);
					temp_new_V[i][k](0, 0) = all_voronoi_cells[i].all_points_in_polygon[k].m_x;
					temp_new_V[i][k](1, 0) = all_voronoi_cells[i].all_points_in_polygon[k].m_y;
					temp_new_V[i][k](2, 0) = all_voronoi_cells[i].all_points_in_polygon[k].m_z;
				}
			}
			temp_V_vis = temp_V;

			Eigen::Vector3d vectorBefore(0, 0, 1);
			Eigen::Vector3d vectorAfter(sampling_subtractive.sample_points[ori].x, sampling_subtractive.sample_points[ori].y, sampling_subtractive.sample_points[ori].z);
			rotMatrix = Eigen::Quaterniond::FromTwoVectors(vectorBefore, vectorAfter).toRotationMatrix();
			for (int i = 0; i < V.rows(); i++)
				temp_V[i] = rotMatrix.inverse() * temp_V[i];
			for (int i = 0; i < V.rows(); i++)
				for (int j = 0; j < temp_new_V[i].size(); j++)
					temp_new_V[i][j] = rotMatrix.inverse() * temp_new_V[i][j];

			// cout << "b" << endl;
			/////////////////calculate normal//////////////////
			// vector<vector<Vector3>> all_normal_of_triangles_in_cells;
			vector<Vector3> all_normal_of_cells;
			// all_normal_of_triangles_in_cells.resize(all_voronoi_cells.size());
			all_normal_of_cells.resize(all_voronoi_cells.size());
			for (int i = 0; i < all_voronoi_cells.size(); i++)
			{
				if (all_voronoi_cells[i].is_available == true && flag_accessible_points[i] == false)
				{
					// all_normal_of_triangles_in_cells[i].resize(all_voronoi_cells[i].all_points_in_polygon.size());
					all_normal_of_cells[i].m_x = all_normal_of_cells[i].m_y = all_normal_of_cells[i].m_z = 0;
					for (int j = 0; j < 1; j++)
					{
						Vector3 v1 = Vector3(temp_V[all_voronoi_cells[i].site](0, 0), temp_V[all_voronoi_cells[i].site](1, 0), temp_V[all_voronoi_cells[i].site](2, 0));
						Vector3 v2 = Vector3(temp_new_V[i][j](0, 0), temp_new_V[i][j](1, 0), temp_new_V[i][j](2, 0));
						Vector3 v3 = Vector3(temp_new_V[i][(j + 1) % all_voronoi_cells[i].all_points_in_polygon.size()](0, 0), temp_new_V[i][(j + 1) % all_voronoi_cells[i].all_points_in_polygon.size()](1, 0), temp_new_V[i][(j + 1) % all_voronoi_cells[i].all_points_in_polygon.size()](2, 0));
						double ans = (v2.m_x - v1.m_x) * (v2.m_y - v3.m_y) - (v2.m_y - v1.m_y) * (v2.m_x - v3.m_x);
						// if (ans > 0)	//is clockwise
						//	swap(v2, v3);
						double na = (v2.m_y - v1.m_y) * (v3.m_z - v1.m_z) - (v2.m_z - v1.m_z) * (v3.m_y - v1.m_y);
						double nb = (v2.m_z - v1.m_z) * (v3.m_x - v1.m_x) - (v2.m_x - v1.m_x) * (v3.m_z - v1.m_z);
						double nc = (v2.m_x - v1.m_x) * (v3.m_y - v1.m_y) - (v2.m_y - v1.m_y) * (v3.m_x - v1.m_x);
						Vector3 vn(na, nb, nc);
						// all_normal_of_triangles_in_cells[i][j] = vn;
						all_normal_of_cells[i].m_x += vn.m_x;
						all_normal_of_cells[i].m_y += vn.m_y;
						all_normal_of_cells[i].m_z += vn.m_z;
					}
					all_normal_of_cells[i] /= all_voronoi_cells[i].all_points_in_polygon.size();
					all_normal_of_cells[i].Normalized();
				}
			}
			//////////////////////////////////////////////////
			// cout << "c" << endl;
			// ofstream vis_unaccessible_points(file_name + "_unaccessible_points.obj");

			file_name_2 = file_name + to_string(cont_num);
			vector<double> max_z_of_cells(all_voronoi_cells.size());
			for (int i = 0; i < all_voronoi_cells.size(); i++)
			{
				max_z_of_cells[i] = MIN_D;
				for (int j = 0; j < all_voronoi_cells[i].all_points_in_polygon.size(); j++)
					max_z_of_cells[i] = max(max_z_of_cells[i], temp_new_V[i][j](2, 0));
			}

			double circle_r;
			int cont_unaccessible_points = 0;
			for (int i = 0; i < all_voronoi_cells.size(); i++)
			{
				if (flag_accessible_points[i] == true)
				{
					continue;
				}

				Vector3 center_point;
				if (all_voronoi_cells[i].is_available == true)
				{
					center_point.m_x = temp_V[all_voronoi_cells[i].site](0, 0) + the_nozzle.cylinder_r * all_normal_of_cells[i].m_x;
					center_point.m_y = temp_V[all_voronoi_cells[i].site](1, 0) + the_nozzle.cylinder_r * all_normal_of_cells[i].m_y;
					center_point.m_z = temp_V[all_voronoi_cells[i].site](2, 0) + the_nozzle.cylinder_r * all_normal_of_cells[i].m_z;
				}

				// vis_unaccessible_points << "v " << temp_V[i](0,0) << " " << temp_V[i](1, 0) << " " << temp_V[i](2, 0) << endl;
				start_time_4 = clock();
				if (ori == 0)
				{
					vis_red_points.push_back(temp_V_vis[i]);
					is_accessible_points[i] = false;
				}
				end_time_4 = clock();
				sum_time += (double(end_time_4) - double(start_time_4)) / CLOCKS_PER_SEC;
				for (int ii = 0; ii < all_voronoi_cells.size(); ii++)
				{
					if (i != ii && all_voronoi_cells[i].is_available == true && all_voronoi_cells[ii].is_available == true)
					{
						bool jud_collision_2 = false;
						// Vector3 v1 = Vector3 (temp_V[all_voronoi_cells[ii].site](0,0), temp_V[all_voronoi_cells[ii].site](1, 0), temp_V[all_voronoi_cells[ii].site](2, 0));
						Vector3 v_boundary;
						if (max_z_of_cells[ii] - center_point.m_z <= 0)
						{
							continue;
						}
						if (max_z_of_cells[ii] - center_point.m_z > the_nozzle.cylinder_height + the_nozzle.ball_r + the_nozzle.carriage_height)
						{
							area_S temp_area_S(ii, ori);
							cont_covered_points[ii]++;
							cont_all_covered_points++;
							continue;
						}
						else if (max_z_of_cells[ii] - center_point.m_z > the_nozzle.cylinder_height + the_nozzle.ball_r)
						{
							if (sqrt(pow(temp_new_V[ii][0](0, 0) - center_point.m_x, 2) + pow(temp_new_V[ii][0](1, 0) - center_point.m_y, 2)) > the_nozzle.carriage_r + 5)
							{
								continue;
							}
						}
						else if (max_z_of_cells[ii] - center_point.m_z <= the_nozzle.cylinder_height + the_nozzle.ball_r)
						{
							if (sqrt(pow(temp_new_V[ii][0](0, 0) - center_point.m_x, 2) + pow(temp_new_V[ii][0](1, 0) - center_point.m_y, 2)) > the_nozzle.cylinder_r + 5)
							{
								continue;
							}
						}
						for (int j = 0; j < all_voronoi_cells[ii].all_points_in_polygon.size(); j++)
						{
							v_boundary = Vector3(temp_new_V[ii][j](0, 0), temp_new_V[ii][j](1, 0), temp_new_V[ii][j](2, 0));
							double diff_z = v_boundary.m_z - center_point.m_z;
							if (diff_z <= 0)
								continue;
							else if (diff_z <= the_nozzle.cylinder_r + the_nozzle.cylinder_height)
							{
								if (pow(v_boundary.m_x - center_point.m_x, 2) + pow(v_boundary.m_y - center_point.m_y, 2) - pow(the_nozzle.cylinder_r, 2) < 0)
								{
									jud_collision_2 = true;
									break;
								}
							}
							else if (diff_z <= the_nozzle.cylinder_r + the_nozzle.cylinder_height + the_nozzle.carriage_height)
							{
								if (pow(v_boundary.m_x - center_point.m_x, 2) + pow(v_boundary.m_y - center_point.m_y, 2) - pow(the_nozzle.carriage_r, 2) < 0)
								{
									jud_collision_2 = true;
									break;
								}
							}
							// v3 = Vector3(temp_new_V[ii][(j + 1) % all_voronoi_cells[ii].all_points_in_polygon.size()](0, 0), temp_new_V[ii][(j + 1) % all_voronoi_cells[ii].all_points_in_polygon.size()](1, 0), temp_new_V[ii][(j + 1) % all_voronoi_cells[ii].all_points_in_polygon.size()](2, 0));
							// jud_collision_2 = JudgeIntersectTriangleAndCircle(v1, v2 , v3, center_point, the_nozzle.cylinder_r);
						}
						if (jud_collision_2 == true)
						{
							cont_covered_points[ii]++;
							cont_all_covered_points++;
						}
						/////////////////////////////////////////////
					}
				}
			}

			// cout << "d" << endl;
			Visual Vis;
			cont_num++;
		}
		//*******************************************//
		// cout << endl << all_the_area_S.size() << endl;
		// cout << endl << cont_number_2 << endl;
		end_time_2 = clock();
		start_time_3 = clock();
		std::vector<std::pair<int, int>> size_with_index(V.rows());
		// 计算每个点集的大小和索引
		for (int i = 0; i < V.rows(); i++)
		{
			size_with_index[i] = { cont_covered_points[i], i };
		}
		// 按照点集大小从大到小排序
		std::sort(size_with_index.begin(), size_with_index.end(), std::greater<>());
		// 计算前10%的数量
		int top_10_percent_count = 0;
		for (int i = 0; i < V.rows(); i++)
		{
			if (cont_covered_points[i] != 0)
				top_10_percent_count++;
		}
		top_10_percent_count = int(top_10_percent_count / 10);
		// 将前10%对应的 flag_covering_points 设为1
		if (cont_all_covered_points != 0)
			for (int k = 0; k < top_10_percent_count; k++)
			{
				int index = size_with_index[k].second;				// 获取原始索引
				new_flag_covering_points[index] = 1;				// 设置对应的 flag
				vis_most_green_points.push_back(temp_V_vis[index]); // 添加到可视化点集
			}

		color_map.resize(vis_most_green_points.size());
		for (int i = 0; i < vis_most_green_points.size(); i++)
			color_map[i] = 1;

		end_time_3 = clock();
	}
	else
	{
		for (int i = 0; i < V.rows(); i++)
		{
			temp_V_vis[i].resize(3, 1);
			temp_V_vis[i](0, 0) = V.row(i).x();
			temp_V_vis[i](1, 0) = V.row(i).y();
			temp_V_vis[i](2, 0) = V.row(i).z();
		}
		for (int i = 0; i < all_voronoi_cells.size(); i++)
		{
			if (flag_accessible_points[i] != true)
			{
				vis_red_points.push_back(temp_V_vis[i]);
				is_accessible_points[i] = false;
			}
		}
	}

	clock_t end_time_obscure = clock();

	/////////////////////////////////////////////////////////

	if (open_vis_red_points == true)
		creat_red_ball(file_name, vis_red_points);
	if (open_vis_green_points == true)
		creat_green_ball(file_name, vis_most_green_points, color_map);

	/////////////////////////////////////////////////////////////////////////////////////////////////
	if (open_count_red_points == true)
	{
		ofstream file_unaccessible_out(file_name + "_ori_" + suf + "_unaccessible_point_count.txt");
		int total_inaccessible_points = 0;
		int total_point_number = flag_accessible_points.size();

		for (int i = 0; i < total_point_number; i++)
		{
			if (!flag_accessible_points[i])
			{
				total_inaccessible_points++;
			}
		}
		file_unaccessible_out << total_point_number << " " << total_inaccessible_points << endl;
		double ratio = 0.0;
		if (total_point_number > 0)
		{
			ratio = double(total_inaccessible_points) / total_point_number * 100.0;
		}
		file_unaccessible_out << std::fixed << std::setprecision(4) << ratio << "%" << endl;
	}
	if (open_calculate_collision_points == true)
	{
		if (open_keep_points)
		{
			for (int i = 0; i < V.rows(); i++)
			{
				if (is_accessible_points[i] == true)
				{
					file_out << V.row(i).x() << " " << V.row(i).y() << " " << V.row(i).z() << " " << NN.row(i).x() << " " << NN.row(i).y() << " " << NN.row(i).z() << " 1 " << "0" << endl;
				}
				else
				{
					file_out << V.row(i).x() << " " << V.row(i).y() << " " << V.row(i).z() << " " << NN.row(i).x() << " " << NN.row(i).y() << " " << NN.row(i).z() << " 0 " << "0" << endl;
				}
			}
		}
	}
	else
	{
		for (int i = 0; i < V.rows(); i++)
		{
			if (is_accessible_points[i] == true)
			{
				file_out << V.row(i).x() << " " << V.row(i).y() << " " << V.row(i).z() << " " << NN.row(i).x() << " " << NN.row(i).y() << " " << NN.row(i).z() << " 2 " << "0"<<endl;
			}
			else
			{
				file_out << V.row(i).x() << " " << V.row(i).y() << " " << V.row(i).z() << " " << NN.row(i).x() << " " << NN.row(i).y() << " " << NN.row(i).z() << " 3 " << "0"<<endl;
			}
		}
	}
	return 0;
}

double HybridManufacturing::OritationScore(cutter the_nozzle)
{

	double sum_time = 0;
	int test_cont_num = 0;
	int cont_num = 0;
	sampling_subtractive.OrientationSamplePoints();
	Eigen::Matrix3d rotMatrix;
	std::vector<bool> flag_accessible_points;
	std::vector<bool> flag_covering_points;
	vector<bool> is_accessible_points(V.rows());
	for (int i = 0; i < V.rows(); i++)
		is_accessible_points[i] = true;
	flag_accessible_points.resize(all_voronoi_cells.size());
	flag_covering_points.resize(all_voronoi_cells.size());
	flag_voronoi_has_been_printed.resize(all_voronoi_cells.size());
	for (int i = 0; i < all_voronoi_cells.size(); i++)
	{
		flag_accessible_points[i] = false;
		flag_voronoi_has_been_printed[i] = true;
		flag_covering_points[i] = false;
	}

	for (int ori = 0; ori < sampling_subtractive.sample_points.size(); ori++)
	{

		///////////////////rotate/////////////////////
		std::vector<Eigen::MatrixXd> temp_V;
		temp_V.resize(V.rows());
		for (int i = 0; i < V.rows(); i++)
		{
			temp_V[i].resize(3, 1);
			temp_V[i](0, 0) = V.row(i).x();
			temp_V[i](1, 0) = V.row(i).y();
			temp_V[i](2, 0) = V.row(i).z();
		}
		vector<std::vector<Eigen::MatrixXd>> temp_new_V;
		temp_new_V.resize(V.rows());
		for (int i = 0; i < V.rows(); i++)
		{
			temp_new_V[i].resize(all_voronoi_cells[i].all_points_in_polygon.size());
			for (int k = 0; k < temp_new_V[i].size(); k++)
			{
				temp_new_V[i][k].resize(3, 1);
				temp_new_V[i][k](0, 0) = all_voronoi_cells[i].all_points_in_polygon[k].m_x;
				temp_new_V[i][k](1, 0) = all_voronoi_cells[i].all_points_in_polygon[k].m_y;
				temp_new_V[i][k](2, 0) = all_voronoi_cells[i].all_points_in_polygon[k].m_z;
			}
		}

		Eigen::Vector3d vectorBefore(0, 0, 1);
		Eigen::Vector3d vectorAfter(sampling_subtractive.sample_points[ori].x, sampling_subtractive.sample_points[ori].y, sampling_subtractive.sample_points[ori].z);
		rotMatrix = Eigen::Quaterniond::FromTwoVectors(vectorBefore, vectorAfter).toRotationMatrix();
		for (int i = 0; i < V.rows(); i++)
			temp_V[i] = rotMatrix.inverse() * temp_V[i];
		for (int i = 0; i < V.rows(); i++)
			for (int j = 0; j < temp_new_V[i].size(); j++)
				temp_new_V[i][j] = rotMatrix.inverse() * temp_new_V[i][j];
		vector<Vector3> all_normal_of_cells;
		all_normal_of_cells.resize(all_voronoi_cells.size());
		vector<vector<cv::Point3d>> temp_vis;
		for (int i = 0; i < all_voronoi_cells.size(); i++)
		{
			if (all_voronoi_cells[i].is_available == true)
			{
				all_normal_of_cells[i].m_x = all_normal_of_cells[i].m_y = all_normal_of_cells[i].m_z = 0;
				for (int j = 0; j < 1; j++)
				{
					Vector3 v1 = Vector3(temp_V[all_voronoi_cells[i].site](0, 0), temp_V[all_voronoi_cells[i].site](1, 0), temp_V[all_voronoi_cells[i].site](2, 0));
					Vector3 v2 = Vector3(temp_new_V[i][j](0, 0), temp_new_V[i][j](1, 0), temp_new_V[i][j](2, 0));
					Vector3 v3 = Vector3(temp_new_V[i][(j + 1) % all_voronoi_cells[i].all_points_in_polygon.size()](0, 0), temp_new_V[i][(j + 1) % all_voronoi_cells[i].all_points_in_polygon.size()](1, 0), temp_new_V[i][(j + 1) % all_voronoi_cells[i].all_points_in_polygon.size()](2, 0));
					double ans = (v2.m_x - v1.m_x) * (v2.m_y - v3.m_y) - (v2.m_y - v1.m_y) * (v2.m_x - v3.m_x);
					// if (ans > 0)	//is clockwise
					//	swap(v2, v3);
					double na = (v2.m_y - v1.m_y) * (v3.m_z - v1.m_z) - (v2.m_z - v1.m_z) * (v3.m_y - v1.m_y);
					double nb = (v2.m_z - v1.m_z) * (v3.m_x - v1.m_x) - (v2.m_x - v1.m_x) * (v3.m_z - v1.m_z);
					double nc = (v2.m_x - v1.m_x) * (v3.m_y - v1.m_y) - (v2.m_y - v1.m_y) * (v3.m_x - v1.m_x);
					Vector3 vn(na, nb, nc);
					// all_normal_of_triangles_in_cells[i][j] = vn;
					all_normal_of_cells[i].m_x += vn.m_x;
					all_normal_of_cells[i].m_y += vn.m_y;
					all_normal_of_cells[i].m_z += vn.m_z;
				}
				all_normal_of_cells[i] /= all_voronoi_cells[i].all_points_in_polygon.size();
				all_normal_of_cells[i].Normalized();

				all_voronoi_cells[i].all_normal_in_all_ori.push_back(all_normal_of_cells[i]);

				vector<cv::Point3d> temp_vec;
				temp_vis.push_back(temp_vec);
				cv::Point3d v_site = cv::Point3d(temp_V[all_voronoi_cells[i].site](0, 0), temp_V[all_voronoi_cells[i].site](1, 0), temp_V[all_voronoi_cells[i].site](2, 0));
				cv::Point3d v_normal = cv::Point3d(all_normal_of_cells[i].m_x * 3 + v_site.x, all_normal_of_cells[i].m_y * 3 + v_site.y, all_normal_of_cells[i].m_z * 3 + v_site.z);
				temp_vis[temp_vis.size() - 1].push_back(v_site);
				temp_vis[temp_vis.size() - 1].push_back(v_normal);
			}
		}
		if (ori == 0)
		{
			Visual vis_normal;
			
		}
		int cont_accessible_points = 0, cont_unaccessible_points = 0;
		double circle_r;

		vector<double> max_z_of_cells(all_voronoi_cells.size());

		for (int i = 0; i < all_voronoi_cells.size(); i++)
		{
			max_z_of_cells[i] = MIN_D;
			for (int j = 0; j < all_voronoi_cells[i].all_points_in_polygon.size(); j++)
				max_z_of_cells[i] = max(max_z_of_cells[i], temp_new_V[i][j](2, 0));
		}

		for (int i = 0; i < all_voronoi_cells.size(); i++)
		{
			if (flag_accessible_points[i] == true)
			{
				cont_accessible_points++;
				continue;
			}
			cont_unaccessible_points++;
			bool jud_collision = false;
			Vector3 center_point;
			if (all_voronoi_cells[i].is_available == true)
			{
				center_point.m_x = temp_V[all_voronoi_cells[i].site](0, 0) + the_nozzle.cylinder_r * all_normal_of_cells[i].m_x;
				center_point.m_y = temp_V[all_voronoi_cells[i].site](1, 0) + the_nozzle.cylinder_r * all_normal_of_cells[i].m_y;
				center_point.m_z = temp_V[all_voronoi_cells[i].site](2, 0) + the_nozzle.cylinder_r * all_normal_of_cells[i].m_z;
			}

			for (int ii = 0; ii < all_voronoi_cells.size(); ii++)
			{
				if (i != ii && all_voronoi_cells[i].is_available == true && all_voronoi_cells[ii].is_available == true)
				{

					// 碰撞检测，三角形与竖直圆柱，暂时用顶点判断//
					bool jud_collision_2 = false;
					// Vector3 v1 = Vector3 (temp_V[all_voronoi_cells[ii].site](0,0), temp_V[all_voronoi_cells[ii].site](1, 0), temp_V[all_voronoi_cells[ii].site](2, 0));
					Vector3 v_boundary;
					if (max_z_of_cells[ii] - center_point.m_z <= 0)
					{
						jud_collision = false;
						continue;
					}
					else if (max_z_of_cells[ii] - center_point.m_z > the_nozzle.cylinder_height + the_nozzle.ball_r + the_nozzle.carriage_height)
					{
						jud_collision = true;
						break;
					}
					else if (max_z_of_cells[ii] - center_point.m_z > the_nozzle.cylinder_height + the_nozzle.ball_r)
					{
						if (sqrt(pow(temp_new_V[ii][0](0, 0) - center_point.m_x, 2) + pow(temp_new_V[ii][0](1, 0) - center_point.m_y, 2)) > the_nozzle.carriage_r + 5)
						{
							jud_collision = false;
							continue;
						}
					}
					else if (max_z_of_cells[ii] - center_point.m_z <= the_nozzle.cylinder_height + the_nozzle.ball_r)
					{
						if (sqrt(pow(temp_new_V[ii][0](0, 0) - center_point.m_x, 2) + pow(temp_new_V[ii][0](1, 0) - center_point.m_y, 2)) > the_nozzle.cylinder_r + 5)
						{
							jud_collision = false;
							continue;
						}
					}
					for (int j = 0; j < all_voronoi_cells[ii].all_points_in_polygon.size(); j++)
					{
						v_boundary = Vector3(temp_new_V[ii][j](0, 0), temp_new_V[ii][j](1, 0), temp_new_V[ii][j](2, 0));
						double diff_z = v_boundary.m_z - center_point.m_z;
						if (diff_z <= 0)
						{
							continue;
						}
						else if (diff_z <= the_nozzle.cylinder_r + the_nozzle.cylinder_height)
						{
							if (pow(v_boundary.m_x - center_point.m_x, 2) + pow(v_boundary.m_y - center_point.m_y, 2) - pow(the_nozzle.cylinder_r, 2) < 0)
							{
								jud_collision_2 = true;
								break;
							}
						}
						else if (diff_z <= the_nozzle.cylinder_r + the_nozzle.cylinder_height + the_nozzle.carriage_height)
						{
							if (pow(v_boundary.m_x - center_point.m_x, 2) + pow(v_boundary.m_y - center_point.m_y, 2) - pow(the_nozzle.carriage_r, 2) < 0)
							{
								jud_collision_2 = true;
								break;
							}
						}
						// v3 = Vector3(temp_new_V[ii][(j + 1) % all_voronoi_cells[ii].all_points_in_polygon.size()](0, 0), temp_new_V[ii][(j + 1) % all_voronoi_cells[ii].all_points_in_polygon.size()](1, 0), temp_new_V[ii][(j + 1) % all_voronoi_cells[ii].all_points_in_polygon.size()](2, 0));
						// jud_collision_2 = JudgeIntersectTriangleAndCircle(v1, v2 , v3, center_point, the_nozzle.cylinder_r);
					}
					if (jud_collision_2 == true)
					{
						jud_collision = true;
						break;
					}
					//////////////////
				}
			}
			if (jud_collision == false)
			{
				flag_accessible_points[i] = true;
			}
		}
		num_inaccessible_points = cont_unaccessible_points;
	}
	int cont_number_2 = 0;
	std::vector<Eigen::MatrixXd> vis_red_points;
	std::vector<Eigen::MatrixXd> vis_green_points;
	std::vector<Eigen::MatrixXd> temp_V_vis;
	std::vector<Eigen::MatrixXd> vis_most_green_points;
	std::vector<int> new_flag_covering_points(V.rows(), 0);
	vector<double> color_map;
	temp_V_vis.resize(V.rows());
		for (int i = 0; i < V.rows(); i++)
		{
			temp_V_vis[i].resize(3, 1);
			temp_V_vis[i](0, 0) = V.row(i).x();
			temp_V_vis[i](1, 0) = V.row(i).y();
			temp_V_vis[i](2, 0) = V.row(i).z();
		}
		for (int i = 0; i < all_voronoi_cells.size(); i++)
		{
			if (flag_accessible_points[i] != true)
			{
				vis_red_points.push_back(temp_V_vis[i]);
				is_accessible_points[i] = false;
			}
		}
		int total_inaccessible_points = 0;
		int total_point_number = flag_accessible_points.size();

		for (int i = 0; i < total_point_number; i++)
		{
			if (!flag_accessible_points[i])
			{
				total_inaccessible_points++;
			}
		}
		double ratio = 0.0;
		if (total_point_number > 0)
		{
			ratio = double(total_inaccessible_points) / total_point_number;
		}
		return ratio;
}
vector<double> HybridManufacturing::all_oritation_score(cutter the_nozzle){
	int size = all_model.size();
	vector<double> result;
	result.resize(size,0.0);
	cout<<3<<endl;
	for(int i = 0; i < size; i++){
		OriModel m = all_model[i];
		cout<<4<<endl;
		
		V = m.V;
		F = m.F;
		NN = m.NN;
		GetVoronoiCells();
		cout<<4<<endl;
		m.score = OritationScore(the_nozzle);
		cout<<5<<endl;
		all_model[i] = m;
		cout<<5<<endl;
		clean_cache();
		cout<<"---------------complete "<<i<<" "<<m.score<<"-----------------"<<endl;
		cout<<endl;
	}
	for(int j = 0; j <size;j++){
		result[j] = all_model[j].score;
	}
	return result;
	
}
void HybridManufacturing::creat_red_ball(string file_name, std::vector<Eigen::MatrixXd> vis_points)
{
	Eigen::MatrixXd V_2;
	Eigen::MatrixXi F_2;

	igl::readOBJ("/public/home/zhangxiao005/chensan/vasco/ball.obj", V_2, F_2);
	ofstream all_balls(file_name + "_ori_"+suf+ "_unaccessible_points.obj");
	for (int i = 0; i < vis_points.size(); i++)
	{
		for (int j = 0; j < V_2.rows(); j++)
			all_balls << "v " << V_2(j, 0) + vis_points[i](0, 0) << " " << V_2(j, 1) + vis_points[i](1, 0) << " " << V_2(j, 2) + vis_points[i](2, 0) << " 0.9" << " 0.05" << " 0.05" << endl;
		for (int j = 0; j < F_2.rows(); j++)
			all_balls << "f " << F_2(j, 0) + i * V_2.rows() + 1 << " " << F_2(j, 1) + i * V_2.rows() + 1 << " " << F_2(j, 2) + i * V_2.rows() + 1 << endl;
	}
	all_balls.close();
}

void HybridManufacturing::creat_green_ball(string file_name, std::vector<Eigen::MatrixXd> vis_points, vector<double> color_map)
{
	Eigen::MatrixXd V_2;
	Eigen::MatrixXi F_2;

	igl::readOBJ("ball.obj", V_2, F_2);
	ofstream all_balls(file_name + "_covering_points.obj");
	for (int i = 0; i < vis_points.size(); i++)
	{
		for (int j = 0; j < V_2.rows(); j++)
			all_balls << "v " << V_2(j, 0) + vis_points[i](0, 0) << " " << V_2(j, 1) + vis_points[i](1, 0) << " " << V_2(j, 2) + vis_points[i](2, 0) << " " << "0.05" << " " << color_map[i] * 1.0 << " " << "0.05" << endl;
		for (int j = 0; j < F_2.rows(); j++)
			all_balls << "f " << F_2(j, 0) + i * V_2.rows() + 1 << " " << F_2(j, 1) + i * V_2.rows() + 1 << " " << F_2(j, 2) + i * V_2.rows() + 1 << endl;
	}
	all_balls.close();
}



double HybridManufacturing::distance_3d(cv::Point3d a, cv::Point3d b)
{
	double distance = sqrt(pow(a.x - b.x, 2) + pow(a.y - b.y, 2) + pow(a.z - b.z, 2));
	return distance;
}

double HybridManufacturing::distance_2d(cv::Point2d a, cv::Point2d b)
{
	double distance = sqrt(pow(a.x - b.x, 2) + pow(a.y - b.y, 2));
	return distance;
}

double HybridManufacturing::distance_3d_vector(VEctor a, VEctor b)
{
	double distance = sqrt(pow(a[0] - b[0], 2) + pow(a[1] - b[1], 2) + pow(a[2] - b[2], 2));
	return distance;
}



