import geopandas as gpd
import pandas as pd
from shapely import LineString, Point

import hydromt_delft3dfm.workflows.crosssections as xsec  # needed to access private functions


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
    # cross-section 3 deliberately has less than 3 points, so it is dropped
    # So there are only 2 rows in the resulting crosssections dataframe
    xyz_crosssections_3 = gpd.GeoDataFrame(
        geometry=[Point(990, 1000), Point(1000, 990)],
        data={"crsid": [3, 3], "order": [1, 2], "z": [8, 8]}, crs=28992)

    # TODO: not sure why we call reset_index() here, it does not seem relevant
    xyz_crosssections = pd.concat([xyz_crosssections_1, xyz_crosssections_2, xyz_crosssections_3]).reset_index(drop=True)
    crosssections = xsec.set_xyz_crosssections(branches=branches, crosssections=xyz_crosssections)
    assert len(crosssections) == 2 # check if the cross-section containing only 2 points is dropped
    assert crosssections.shape == (2,18)
    #TODO more checks can be added


def test_set_xyz_crosssections_not_overlapping():
    branches = gpd.GeoDataFrame(
        data={"frictionid": ["Manning_0.023"], "frictiontype": ["Manning"], "frictionvalue": [0.023]},
        geometry=[LineString([[0, 0], [1000, 1000]])],
        crs=28992,
    )

    # deliberately passing crosssections that are not overlapping with the branch
    # TODO: When combining the crs below with the test above, this unexpected error
    #  occurs: "NotImplementedError: Mixed geometry dataframes are not yet supported."
    #  To be fixed in https://github.com/Deltares/hydromt_delft3dfm/issues/379
    xyz_crosssections_4 = gpd.GeoDataFrame(
        geometry=[Point(1000, 980), Point(1010, 970), Point(1020, 960)],
        data={"crsid": [4, 4, 4], "order": [1, 2, 3], "z": [9, -1, 0]}, crs=28992)

    xyz_crosssections = xyz_crosssections_4
    crosssections = xsec.set_xyz_crosssections(branches=branches, crosssections=xyz_crosssections)
    assert crosssections.empty

