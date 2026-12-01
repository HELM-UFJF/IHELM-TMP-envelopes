%% civ.m
% Intervalo complexo em forma retangular: re e im sao intervalos reais (iv).
% Produto e divisao em forma retangular (padrao em fluxo de potencia
% holomorfico); sofrem do efeito de dependencia como qualquer aritmetica
% intervalar ingenua.
%
% UFJF/PPEE - Autor: Glaucus R. S. Lima
% Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
% Metodo: IHELM/TMP (Interval Holomorphic Embedding Load Flow via Total
% Multiplication of Polynomials)
classdef civ
    properties
        re
        im
    end
    methods
        function r = civ(a, b)
            if nargin == 0
                r.re = iv();
                r.im = iv();
                return
            end
            if nargin == 1
                if isa(a, 'civ')
                    r.re = a.re;
                    r.im = a.im;
                elseif isa(a, 'iv')
                    r.re = a;
                    r.im = iv(zeros(size(a.lo)));
                else
                    r.re = iv(real(a));
                    r.im = iv(imag(a));
                end
                return
            end
            r.re = iv(a);
            r.im = iv(b);
        end
        function r = real(a)
            r = a.re;
        end
        function r = imag(a)
            r = a.im;
        end
        function r = mid(a)
            r = mid(a.re) + 1i * mid(a.im);
        end
        function varargout = size(a, varargin)
            [varargout{1:max(nargout,1)}] = size(a.re, varargin{:});
        end
        function r = numel(a, varargin)
            r = numel(a.re);
        end
        function r = length(a)
            r = length(a.re);
        end
        function r = isscalar(a)
            r = isscalar(a.re);
        end
        function r = end(a, k, n)
            sz = size(a.re);
            if n == 1
                r = prod(sz);
            else
                r = sz(k);
            end
        end
        function r = subsref(a, s)
            switch s(1).type
                case '()'
                    r = civ(a.re(s(1).subs{:}), a.im(s(1).subs{:}));
                case '.'
                    r = a.(s(1).subs);
                otherwise
                    error('civ: indexacao nao suportada');
            end
            if numel(s) > 1
                r = subsref(r, s(2:end));
            end
        end
        function a = subsasgn(a, s, b)
            if ~strcmp(s(1).type, '()')
                error('civ: atribuicao nao suportada');
            end
            b                = civ.cvt(b);
            re               = a.re;
            im               = a.im;
            re(s(1).subs{:}) = b.re;
            im(s(1).subs{:}) = b.im;
            a.re             = re;
            a.im             = im;
        end
        function r = uminus(a)
            r = civ(-a.re, -a.im);
        end
        function r = conj(a)
            r = civ(a.re, -a.im);
        end
        function r = plus(a, b)
            a = civ.cvt(a);
            b = civ.cvt(b);
            r = civ(a.re + b.re, a.im + b.im);
        end
        function r = minus(a, b)
            a = civ.cvt(a);
            b = civ.cvt(b);
            r = civ(a.re - b.re, a.im - b.im);
        end
        function r = times(a, b)
            a = civ.cvt(a);
            b = civ.cvt(b);
            r = civ(a.re .* b.re - a.im .* b.im, a.re .* b.im + a.im .* b.re);
        end
        function r = rdivide(a, b)
            a = civ.cvt(a);
            b = civ.cvt(b);
            % a/b = a * conj(b) / (|b|^2)
            d = sqr(b.re) + sqr(b.im);
            n = times(a, conj(b));
            r = civ(n.re ./ d, n.im ./ d);
        end
        function r = mrdivide(a, b)
            if ~isscalar(b)
                error('civ: mrdivide so com divisor escalar');
            end
            r = rdivide(a, b);
        end
        function r = mtimes(a, b)
            if isscalar(a) || isscalar(b)
                r = times(a, b);
                return
            end
            a = civ.cvt(a);
            b = civ.cvt(b);
            r = civ(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
        end
        function r = abs(a)
            r = sqrt(sqr(a.re) + sqr(a.im));
        end
        function r = sum(a, varargin)
            r = civ(sum(a.re, varargin{:}), sum(a.im, varargin{:}));
        end
        function r = transpose(a)
            r = civ(a.re.', a.im.');
        end
        function r = ctranspose(a)
            r = civ(a.re.', -a.im.');
        end
        function r = diag(a, varargin)
            r = civ(diag(a.re, varargin{:}), diag(a.im, varargin{:}));
        end
        function r = horzcat(varargin)
            re = cell(1, nargin);
            im = cell(1, nargin);
            for k = 1:nargin
                x = civ.cvt(varargin{k});
                re{k} = x.re;
                im{k} = x.im;
            end
            r = civ(horzcat(re{:}), horzcat(im{:}));
        end
        function r = vertcat(varargin)
            re = cell(1, nargin);
            im = cell(1, nargin);
            for k = 1:nargin
                x = civ.cvt(varargin{k});
                re{k} = x.re;
                im{k} = x.im;
            end
            r = civ(vertcat(re{:}), vertcat(im{:}));
        end
        function r = hull(a, b)
            a = civ.cvt(a);
            b = civ.cvt(b);
            r = civ(hull(a.re, b.re), hull(a.im, b.im));
        end
        function r = in(z, a)
            a = civ.cvt(a);
            r = in(real(z), a.re) & in(imag(z), a.im);
        end
        function disp(a)
            if isscalar(a.re)
                fprintf('[%.10g, %.10g] + i[%.10g, %.10g]\n', a.re.lo, a.re.hi, a.im.lo, a.im.hi);
            else
                fprintf('intervalo complexo %dx%d\n', size(a.re, 1), size(a.re, 2));
            end
        end
    end
    methods (Static)
        function r = cvt(x)
            if isa(x, 'civ')
                r = x;
            else
                r = civ(x);
            end
        end
    end
end
