module PLASIMOHDF5Ext

using PLASIMO
using PLASIMO: VTKMesh, ncells
using HDF5

# Fixed-length ASCII string attribute (as h5py's `np.bytes_` writes it).
function _strattr(obj, name, s::String)
    dt = HDF5.Datatype(HDF5.API.h5t_copy(HDF5.API.H5T_C_S1))
    HDF5.API.h5t_set_size(dt, sizeof(s))
    HDF5.API.h5t_set_strpad(dt, HDF5.API.H5T_STR_NULLPAD)
    HDF5.API.h5t_set_cset(dt, HDF5.API.H5T_CSET_ASCII)
    attr = create_attribute(obj, name, dt, HDF5.Dataspace(HDF5.API.h5s_create(HDF5.API.H5S_SCALAR)))
    HDF5.API.h5a_write(attr, dt, Vector{UInt8}(s))
    close(attr); close(dt)
end

# VTKHDF 2.0 UnstructuredGrid, one partition, static geometry: every step
# points at the same geometry (offsets 0); the data arrays hold the steps one
# after the other.
function PLASIMO._writevtkhdf(path::AbstractString, mesh::VTKMesh, names::Vector{String},
                              ts::AbstractVector, ks::AbstractVector, getvalues)
    tmp = path * ".part"
    nsteps = length(ks)
    np = size(mesh.points, 2); nc = ncells(mesh)
    n = mesh.association == :point ? np : nc
    h5open(tmp, "w") do f
        root = create_group(f, "VTKHDF")
        attributes(root)["Version"] = Int64[2, 0]
        _strattr(root, "Type", "UnstructuredGrid")
        root["NumberOfPoints"] = Int64[np]
        root["NumberOfCells"] = Int64[nc]
        root["NumberOfConnectivityIds"] = Int64[length(mesh.connectivity)]
        root["Points"] = mesh.points
        root["Connectivity"] = mesh.connectivity
        root["Offsets"] = mesh.offsets
        root["Types"] = mesh.types
        pd = create_group(root, "PointData"); cd = create_group(root, "CellData")
        create_group(root, "FieldData")
        data = mesh.association == :point ? pd : cd
        dsets = [create_dataset(data, nm, Float64, (n * nsteps,); chunk=(max(1, min(n, 1 << 20)),))
                 for nm in names]

        steps = create_group(root, "Steps")
        attributes(steps)["NSteps"] = nsteps
        steps["Values"] = Float64.(collect(ts))
        steps["PartOffsets"] = zeros(Int64, nsteps)
        steps["NumberOfParts"] = ones(Int64, nsteps)
        steps["PointOffsets"] = zeros(Int64, nsteps)
        steps["CellOffsets"] = zeros(Int64, 1, nsteps)            # (NSteps, NTopologies = 1)
        steps["ConnectivityIdOffsets"] = zeros(Int64, 1, nsteps)
        offs = [Int64((s - 1) * n) for s in 1:nsteps]
        pdo = create_group(steps, "PointDataOffsets"); cdo = create_group(steps, "CellDataOffsets")
        create_group(steps, "FieldDataOffsets")
        for nm in names
            (mesh.association == :point ? pdo : cdo)[nm] = offs
        end

        for (s, k) in enumerate(ks), j in eachindex(names)
            dsets[j][(s-1)*n+1:s*n] = getvalues(j, k)
        end
    end
    mv(tmp, path; force=true)
    return path
end

end
