#pragma once
#ifndef HYBRIDMANUFACTURING_H_
#define HYBRIDMANUFACTURING_H_
//#include "polygon.h"
//#include "Mygraph.h"
//#include "data.h"
//#include "sample_on_ball.h"
#include  <set>
#include  <vector>
#include  <string>

#include<igl/readOBJ.h>
#include<igl/readSTL.h>
#include<igl/writeOBJ.h>
#include<igl/writeSTL.h>
#include<queue>
#include <algorithm>
#include <Eigen/Dense>
#include<iostream>
#include <cmath>
#include <regex>
#include <array>
#include <string>
#include<sstream>
#include<map>
#include <cmath>
#include "katana.h"//！
#include"layer_graph.h"//！
#include<list>

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
//#include "gco-v3.0\GCoptimization.h"

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/convex_hull_2.h>
#include <CGAL/Convex_hull_traits_adapter_2.h>
#include <CGAL/property_map.h>
#include <CGAL/boost/graph/IO/OBJ.h>
#include <CGAL/boost/graph/IO/STL.h>
#include <vector>
#include <numeric>
#include "generateClosedTube.h"
#include"PolygonIntersection.h"
#include <cstdio>
#include <cstdlib>

//#include "vectornd.h"
//#include "geometry.h"
//#include "importstl.h"
//#include "exportobj.h"
#include <tuple>
//#include <ranges>
//#include"Point3f.h"

//#include <CGAL/intersections.h>
//#include <CGAL/Cartesian.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/Polygon_2_algorithms.h>
#include <CGAL/draw_polygon_2.h>
#include <iostream>
#include<igl/per_vertex_normals.h>
//#include"earcut.hpp"
typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef K::Point_2 Point_2;
typedef CGAL::Polygon_2<K>  Polygon_2;

using namespace std;
using VEctor = std::array<double, 3>;
using TRiangle = std::array<int, 3>;


struct area_S
{
	int id_to_point;
	int id_ori;
	area_S(int a = 0, int b = 0) {
		id_to_point = a;
		id_ori = b;
	}
};

struct all_value
{
	double large_base;
	double value_of_self_support;
	double value_of_area_S;
	double value_of_more_slice_layers;
	double value_of_less_clipping_plane;
	double value_of_distance_to_fragile_regions;
	double value_of_covering_points;
	double value_of_fragile;
	double number_of_remaining_face;
	double value_of_orientation;
	double value_of_projected;
};

class Slicer_2
{
public:
	// Vertex and face data.
	//using Vector = array<double, 3>;
	//using Triangle = array<int, 3>;
	std::vector<VEctor>     positions;
	std::vector<TRiangle>   triangles;
	vector<bool> jud_plane;

	// Cutting plane used for slicing.
	VEctor origin;
	VEctor normal;

	//
	// Clear mesh.
	//
	void clear()
	{
		positions.clear();
		triangles.clear();
	}

	//
	// Load OBJ file.
	//
	bool load(std::string filename)
	{
		clear();
		// Open the file.
		std::ifstream file(filename);
		if (!file) return false;
		// Read file line by line.
		std::string line;
		while (std::getline(file, line))
		{
			// Read first word in line.
			std::istringstream iss(line);
			std::string prefix;
			iss >> prefix;

			// If vertex.
			if (prefix == "v")
			{
				VEctor p;
				iss >> p[0] >> p[1] >> p[2];
				positions.push_back(p);
			}

			// If triangle.
			else if (prefix == "f")
			{
				TRiangle t;
				iss >> t[0] >> t[1] >> t[2];
				for (int i = 0; i < 3; i++)
					t[i]--;
				triangles.push_back(t);
			}

			// If something else.
			else
			{
				// We ignore the line if it's not a vertex or triangle.
			}
		}
		return true;
	}

	//
	// Save OBJ file.
	//
	bool save(std::string filename)
	{
		// Open the file.
		std::ofstream file(filename);
		if (!file) return false;
		// Write vertices.
		for (VEctor p : positions)
		{
			file << "v " << p[0] << " " << p[1] << " " << p[2] << std::endl;
		}
		// Write triangles.
		for (TRiangle t : triangles)
		{
			for (int i = 0; i < 3; i++)
				t[i]++;
			file << "f " << t[0] << " " << t[1] << " " << t[2] << std::endl;
		}
		return true;
	}

	//
	// Slice mesh by plane.
	//
	void cut()
	{
		// We loop on all triangle indices (tid) in the mesh.
		// The do_triangle function is called on each tid,
		// and will split the triangle when required.
		//
		// If do_triangle returns false, the triangle doesn't intersect the mesh.
		// The mesh (and triangle) is unchanged and we go the next triangle (tid+=1).
		//
		// If do_triangle return true, the triangle intersects the mesh.
		// The triangle has been modified and a new triangle has been appended to the mesh.
		// Since the modified triangle might still require splitting, we stay on it (tid+=0).
		// The new appended triangle will be processed at the end.
		//
		// See do_triangle.png for a picture.

		intersections.clear();
		if (origin[0] == 0 && origin[1] == 0 && origin[2] == 0) return;
		for (size_t tid = 0; tid < triangles.size(); tid += !do_triangle(tid));
	}


private:

	// Floating point arithmetic is non-exact which might
	// cause problems when computing intersections.
	// We fix that using a hardcoded precision value.
	static constexpr double precision = 0.0000001; //0.00001;

	// Keep track of indices of intersection points.
	std::map<std::pair<int, int>, int> intersections;
	//
	// Compute lambda such that lambda*P + (1-lambda)*Q
	// is the intersection between the plane and line PQ.
	//      lambda is in [0, 1]   =>  [PQ] intersects plane
	//      lambda is infinite    =>  [PQ] parallel to plane
	//      lambda is NaN         =>  [PQ] contained in plane
	//
	double get_lambda(VEctor p, VEctor q)
	{
		double num = (origin[0] - q[0]) * normal[0]
			+ (origin[1] - q[1]) * normal[1]
			+ (origin[2] - q[2]) * normal[2];

		double den = (p[0] - q[0]) * normal[0]
			+ (p[1] - q[1]) * normal[1]
			+ (p[2] - q[2]) * normal[2];
		if (abs(num) < 0.0000000001 || abs(den) < 0.0000000001)//�¼Ӳ���  \\if (abs(num) < 0.0000000001 && abs(den) < 0.0000000001)//�¼Ӳ���
			return 0.0;
		else
			return num / den;
	}

	//
	// If edge [ij] intersects plane, add intersection vertex to mesh and return its index.
	// If the intersection vertex has already been computed before, only return its index.
	// If intersection does not exist, return -1.
	//
	int get_intersection(int i, int j)
	{
		// We require i<j.
		if (i > j) std::swap(i, j);
		if (i < 0 || j < 0) {
			cout << "����" << endl;
		}
		// Compute lambda and return -1 if no intersection.
		VEctor p = positions[i];
		VEctor q = positions[j];
		double lambda = get_lambda(p, q);
		if (!std::isfinite(lambda) || lambda < precision || lambda > 1 - precision) return -1;

		// If the intersection has already been computed, return its index.
		auto key = std::make_pair(i, j);
		auto found = intersections.find(key);
		if (found != intersections.end()) return found->second;

		// Otherwise, compute the intersection, append it to the mesh, and return its index.
		int m = positions.size();
		positions.push_back(
			{
				lambda * p[0] + (1 - lambda) * q[0],
				lambda * p[1] + (1 - lambda) * q[1],
				lambda * p[2] + (1 - lambda) * q[2]
			});
		intersections[key] = m;
		return m;
	}

	//
	// If triangle tid intersects plane, split it and returns true.
	// Otherwise do nothing and return false.
	//
	bool do_triangle(int tid)
	{
		for (int n = 0; n < 3; n++)
		{
			int i = triangles[tid][n];
			int j = triangles[tid][(n + 1) % 3];
			int k = triangles[tid][(n + 2) % 3];

			// If edge [jk] intersects plane.
			int m = get_intersection(j, k);
			if (m != -1)
			{
				/*if (triangles.size() > 7568)
					break;*/

				triangles.push_back({ i, j, m });
				triangles[tid] = { i, m, k };
				jud_plane.push_back(true);
				return true;
			}
		}
		return false;
	}

public:

	//
	// Read JSON file with plane coordinates.
	//
	bool read_json(const std::string& filename)
	{
		std::string json;
		std::ifstream file(filename);
		if (!file) return false;
		std::stringstream buffer;
		buffer << file.rdbuf();

		json = buffer.str();
		json = std::regex_replace(json, std::regex(".*\"origin\"[^[]+[[]", std::regex::extended), "");
		json = std::regex_replace(json, std::regex("([]].*)|,", std::regex::extended), "");
		std::istringstream(json) >> origin[0] >> origin[1] >> origin[2];

		json = buffer.str();
		json = std::regex_replace(json, std::regex(".*\"normal\"[^[]+[[]", std::regex::extended), "");
		json = std::regex_replace(json, std::regex("([]].*)|,", std::regex::extended), "");
		std::istringstream(json) >> normal[0] >> normal[1] >> normal[2];

		return true;

		// Note: I am aware that parsing a JSON file using regular expressions is bad practice,
		// and that the above code is difficult to understand and will fail for some inputs.
		// This is only a toy project.
	}
};

struct VoronoiCell
{
	//int index_of_V;
	bool is_available;
	int site;
	vector<int> adjacent_cells;
	//Vector3 site_normal;
	vector<Vector3> all_points_in_polygon;
	vector<Vector3> all_normal_in_all_ori;
};
struct OriModel
{
	Eigen::MatrixXd V;
	Eigen::MatrixXi F;
	Eigen::MatrixXd NN;
	double score;
};

//struct face
//{
//	int v1, v2, v3;
//	face(int v11 = -1, int v22 = -1, int v33 = -1)
//	{
//		v1 = v11;
//		v2 = v22;
//		v3 = v33;
//	}
//};

//struct SamplePoints
//{
//	vector<cv::Point3d> all_sample_points;
//	vector<int> id_face_in_ori_mesh;
//	vector<vector<Vector3>> all_normals_in_all_ori;
//};

class HybridManufacturing
{
public:
	HybridManufacturing(std::string file_name, std::string suf, Eigen::MatrixXd V, Eigen::MatrixXi F, Eigen::MatrixXd NN);
	HybridManufacturing(std::string file_name, std::string suf, Eigen::MatrixXd V, Eigen::MatrixXi F, Eigen::MatrixXd NN,const std::string& filename);
	~HybridManufacturing();
	void clean_cache();
	vector<OriModel> _load_ori_model(const vector<Eigen::Matrix3d> all_rotMatrix, Eigen::MatrixXd V1, Eigen::MatrixXi F1, Eigen::MatrixXd N1);
	vector<Eigen::Matrix3d> _load_matrices(const std::string& filename);



	void GetVoronoiCells();
	bool JudgeIntersectTriangleAndCircle(Vector3 v1, Vector3 v2, Vector3 v3, Vector3 center, double r);

	

	int CollisionDetectionForSubtractiveManufacturing(cutter the_nozzle, clock_t start_time_collision);
	vector<double> all_oritation_result();

	double OritationScore(cutter the_nozzle);
	vector<double> all_oritation_score(cutter the_nozzle);


	
	int keepToolParam();

	void creat_red_ball(string file_name, std::vector<Eigen::MatrixXd> vis_points);
	void creat_green_ball(string file_name, std::vector<Eigen::MatrixXd> vis_points, vector<double> color_map);
	double distance_3d(cv::Point3d a, cv::Point3d b);
	double distance_2d(cv::Point2d a, cv::Point2d b);
	double distance_3d_vector(VEctor a, VEctor b);
	void detect_collision_with_printing_platform(int& index, vector<int>& candidate_nodes, vector<all_value>& all_calculated_value, vector<vector<cv::Point3d>> all_cut_layers, Eigen::Vector3d ori_now, nozzle the_nozzle);
	//void subtractive_accessibility_decomposition(vector<TRiangle> need_detect_triangle, int height_of_beam_search, int cont_number_of_queue, cutter cutting_tool, Slicer_2 current_slicer);
	//vector<vector<vector<cv::Point3d>>> DFS_search(Layer_Graph layer_graph, vector<vector<int>>& final_pathes_include_S, vector<vector<int>>& final_pathes_include_sample_points, vector<bool> judge_S_be_searched, vector<vector<int>>& all_cut_layers, vector<vector<int>>& all_cut_layers_dependency_layer, vector<vector<int>>& final_paths_include_covering_points, vector<bool> judge_covering_points_be_searched, vector<vector<area_S>> ori_all_the_covering_points);
	//vector<int> GeneralGraph_DArraySArraySpatVarying(int num_pixels, int num_labels, vector<std::vector<int>> data_value, vector<std::vector<int>> pixels_relations, vector<int> length_edges);
	bool open_vis_voronoi;
	bool open_vis_red_points;
	bool open_vis_green_points;
	bool open_change_orientation;
	bool open_vis_stair_case;
	bool open_count_red_points;
	bool open_calculate_collision_points;
	bool open_keep_points;
	bool if_debug;
	bool if_keep_other_info;
	Eigen::MatrixXd V;
	vector<Eigen::MatrixXd> V_2;
	Eigen::MatrixXi F;
	Eigen::MatrixXd NN;
	vector<Eigen::Matrix3d> rotation_matrices;



	vector<OriModel> all_model;



	vector<Vector3> V_bottom;
	vector<vector<Vector3>> normal_all_ori_V;
	vector<vector<bool>> is_fragile_V;
	vector<vector<area_S>> all_the_area_S;
	vector<vector<area_S>> all_the_covering_points;
	map<int, int> map_S_and_vertex;
	map<int, int> map_S_and_vertex_inv;
	map<int, int> map_covering_points_and_vertex;
	map<int, int> map_covering_points_and_vertex_inv;
	vector<int> flag_voronoi_has_been_printed;
	vector<saved_mesh> all_saved_mesh;
	SAMPLE_ON_BALL sampling_subtractive;

	vector<VoronoiCell> all_voronoi_cells;
	vector<vector<int>> ori_num_points_of_ori_in_all_the_area_S;
	vector<vector<int>> pathes_include_S, pathes_include_sample_points, paths_include_covering_points;
	vector<vector<int>> all_cut_layers, all_cut_layers_dependency_layer;
	vector<vector<area_S>> ori_all_the_covering_points;
	vector<vector<vector<cv::Point3d>>> all_solutions_of_selected_layers;
	vector<vector<vector<cv::Point3d>>> all_solutions_of_selected_layers_contain;

	double time_build_subtractive_graph;
	int num_inaccessible_points;
	int cont_extra_additive_orientation;
	string file_name;
	string suf;
};




#endif