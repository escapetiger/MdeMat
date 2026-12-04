classdef TestPlainValues < matlab.unittest.TestCase
    methods (Test)
        function nativeValueTreesPreserveNumericAndTextCategories(test)
            value = struct('Parameters', {{single([1, NaN]), complex(2, 3), ...
                sparse([0, Inf]), uint64(7), logical([1, 0]), 'label', ...
                ["first", "second"], struct('Nested', {{1, []}})}});
            test.verifyTrue(mdemat.utils.base.isPlainValue(value));
            test.verifyTrue(mdemat.utils.base.isPlainValue(string(missing)));
            % This checks data categories, not the finite-domain contract of
            % a particular algorithm; Inf/NaN are not silently reclassified.
            test.verifyTrue(mdemat.utils.base.isPlainValue([NaN, Inf, -Inf]));
        end

        function callbacksAndResourcesAreRejectedAtEveryDepth(test)
            resource = containers.Map({'opaque'}, {1});
            values = {@(x) x, resource, datetime(2026, 1, 1), ...
                {1, struct('Callback', @(x) x)}, ...
                struct('Parameters', {{"label", {resource}}})};
            for k = 1:numel(values)
                test.verifyFalse(mdemat.utils.base.isPlainValue(values{k}));
            end
        end

        function emptyTreesAndEveryStructArrayEntryAreChecked(test)
            for value = {[], cell(0, 2), strings(0, 2), struct(), ...
                    repmat(struct('Parameters', []), 0, 2)}
                test.verifyTrue(mdemat.utils.base.isPlainValue(value{1}));
            end
            values = repmat(struct('Parameters', []), 2, 2);
            values(2, 2).Parameters = {1, struct('Label', "last")};
            test.verifyTrue(mdemat.utils.base.isPlainValue(values));
            values(2, 2).Parameters{2}.Callback = @sin;
            test.verifyFalse(mdemat.utils.base.isPlainValue(values));
        end
    end
end
