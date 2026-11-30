@testset "Obstruction labels" begin
    labels = mr.Geometries.User.Obstructions.ObstructionLabels

    @test labels.obstruction_label(0) === :undefined
    @test labels.obstruction_label(1) === :soma
    @test labels.obstruction_label(7) === :glia_processes
    @test labels.obstruction_label(8) === :custom_8
    @test labels.obstruction_label(:axon) === :axon
    @test labels.obstruction_label(:custom_100) === :custom_100

    @test labels.swc_type_id(:undefined) == 0
    @test labels.swc_type_id(:axon) == 2
    @test labels.swc_type_id(:custom) == 5
    @test labels.swc_type_id(:custom_8) == 8
    @test isnothing(labels.swc_type_id(:myelin))
    @test labels.is_obstruction_label(:custom_8)
    @test !labels.is_obstruction_label(:custom_7)

    @test_throws ArgumentError labels.obstruction_label(-1)
    @test_throws ArgumentError labels.obstruction_label(:myelin)
    @test_throws ArgumentError labels.obstruction_label(:custom_7)
    @test_throws ArgumentError labels.obstruction_label("axon")
end
