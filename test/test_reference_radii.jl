# Independent spherical field vectors (nT) at r km
# Jupiter: rjwilson-LASP/PSH cf7e712 and libinternalfield 9a6b6e5.
# Mars: pyshtools 4.14.1 MakeMagGridPoint on Zenodo 3876714, 3876495, 5503849.
@testset "$name at a physical distance" for (body, name, r, θ, φ, expected) in [
        (:jupiter, "vip4", 107238.0, 0.7, 1.2, [168047.684007843, 77647.0010903981, -17660.6217114327]),
        (:jupiter, "o6", 107238.0, 0.7, 1.2, [140815.128335117, 81649.4228519738, -17760.1088140691]),
        (:jupiter, "sha", 107238.0, 0.7, 1.2, [109649.165087485, 78281.6191848255, -26083.4787984955]),
        (:mars, "langlais2019", 3543.5, 2.4, 3.1, [721.718010052052, -696.7386139310956, 255.3098530102586]),
        (:mars, "mh2014", 3543.5, 2.4, 3.1, [683.2444260970858, -697.3816202849118, 246.5914270635875]),
        (:mars, "cain2003", 3543.5, 2.4, 3.1, [673.7602096891028, -699.8869082076258, 242.32527907245196]),
    ]
    model = load_model(body, name)
    @test model(r / model.radius, θ, φ) ≈ expected rtol = 1.0e-12
end
