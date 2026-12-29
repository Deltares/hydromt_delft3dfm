from os.path import abspath, dirname, join

import geopandas as gpd
import pandas as pd
from shapely import LineString, Point

import hydromt_delft3dfm.workflows.crosssections as xsec  # needed to access private functions

EXAMPLEDIR = join(dirname(abspath(__file__)), "..", "examples")


def test_xyz_crosssections_drop_only_unmatched_profiles(caplog):
    branches = gpd.GeoDataFrame(
        {
            "frictionid": ["Manning_0.023"],
            "frictiontype": ["Manning"],
            "frictionvalue": [0.023],
        },
        geometry=[LineString([(0, 0), (10, 0)])],
        crs=28992,
    )
    # Profile 4 misses the end of the branch by less than the snapping tolerance.
    profiles = gpd.GeoDataFrame(
        {"crsid": [4, 4, 4, 7, 7, 7], "order": [1, 2, 3] * 2, "z": [2, 0, 2] * 2},
        geometry=[Point(x, y) for x in (11, 3) for y in (-1, 0, 1)],
        crs=branches.crs,
    )

    result = xsec.set_xyz_crosssections(branches, profiles)

    assert result["crsdef_id"].tolist() == [7]
    assert result["crsloc_chainage"].tolist() == [3.0]
    assert result.geometry.iloc[0] == Point(3, 0)
    assert "Crosssection with id: [4]" in caplog.text


def test_set_xyz_crosssections():
    # test on a single branch with 3 cross-sections (id = 1 .. 3)
    branches = gpd.GeoDataFrame(
        data={"frictionid": ["Manning_0.023"], "frictiontype": ["Manning"], "frictionvalue": [0.023]},
        geometry=[LineString([[0, 0], [1000, 1000]])],
        crs=28992,
    )
    
    xyz_crosssections_1 = gpd.GeoDataFrame(
        geometry=[Point(-10, 1), Point(0, 1), Point(10, 2), Point(20, 2)],
        data={"crsid": [1, 1, 1, 1], "order": [1, 2, 3, 4], "z": [10, 0, 1, 11]}, crs=28992)
    xyz_crosssections_2 = gpd.GeoDataFrame(
        geometry=[Point(890, 900), Point(900, 895), Point(910, 890), Point(920, 890)],
        data={"crsid": [2, 2, 2, 2], "order": [1, 2, 3, 4], "z": [9, -1, 0, 10]}, crs=28992)
    # cross-section 3 deliberately has too few points
    xyz_crosssections_3 = gpd.GeoDataFrame(
        geometry=[Point(995, 995), Point(1005, 1005)],
        data={"crsid": [3, 3], "order": [1, 2], "z": [8, 8]}, crs=28992)
    
    xyz_crosssections = pd.concat([xyz_crosssections_1, xyz_crosssections_2, xyz_crosssections_3]).reset_index(drop=True)
    crosssections = xsec.set_xyz_crosssections(branches=branches, crosssections=xyz_crosssections)
    assert len(crosssections) == 2 # check if the cross-section containing only 2 points is dropped
    assert crosssections.shape == (2,18)
    #TODO more checks can be added
