using NIfTI, Makie, Test

@testset "Makie extension" begin
    data = reshape(Int16.(1:24), 2, 3, 4)
    vol = NIVolume(data; voxel_size=(2, 1, 0.5), scl_slope=2, scl_inter=1)

    x, y, z, v = Makie.convert_arguments(Makie.Volume, vol)
    @test v == 2 .* data .+ 1
    @test eltype(v) == Float32
    @test (x[1], x[2]) == (-1, 3)  # centres 0 and 2, edges one half voxel out
    @test (y[1], y[2]) == (-0.5, 2.5)
    @test (z[1], z[2]) == (-0.25, 1.75)

    xs, ys, zs, v = Makie.convert_arguments(Makie.VolumeSlices, vol)
    @test xs == [0, 2] && ys == [0, 1, 2] && zs == [0, 0.5, 1, 1.5]
    @test v == 2 .* data .+ 1

    x, y, z, v = Makie.convert_arguments(Makie.Contour, vol)
    @test (x[1], x[2]) == (-1, 3)

    # a voxel size of 0 is taken as 1 mm
    xs, ys, zs, v = Makie.convert_arguments(Makie.VolumeSlices, NIVolume(data; voxel_size=(0, 1, 1)))
    @test xs == [0, 1]

    @test volume(vol) isa Makie.FigureAxisPlot

    @test_throws "abs.(vol)" Makie.convert_arguments(Makie.Volume, NIVolume(rand(ComplexF32, 2, 2, 2)))
end
